#!/usr/bin/env bash
# Download the GDC controlled-access files listed in a GDC manifest.
#
# Usage:
#   scripts/download_gdc_controlled.sh [MANIFEST] [OUT_DIR]
#
# Defaults:
#   MANIFEST  data/controlled_access/PanCan-Germline_Controlled_GDC-Manifest.txt
#   OUT_DIR   data/controlled_access
#
# Environment:
#   GDC_TOKEN_FILE      path to the token downloaded from the GDC Data Portal
#                       (default: ~/.gdc/gdc-user-token.txt)
#   GDC_CONNECTIONS     parallel connections for large files (default: 16)
#   GDC_CHUNK_MB        chunk size in MB for large files, whole MB only (default: 64)
#   GDC_PARALLEL_MIN_MB files at least this big use parallel chunks (default: 256)
#   DRY_RUN=1           print the plan and exit without contacting the GDC
#
# Why parallel: the GDC API caps each connection at roughly 0.25 MB/s,
# so a single stream needs more than a day for the 28.6 GB VCF.
# Large files are split into byte ranges that are fetched concurrently
# and written straight to their final offset in a preallocated .pdl file.
#
# The token is sent to curl through stdin, so it never shows up in `ps` or shell history.
# Redirects are not followed, so the token cannot be forwarded to another host.
# Every file is verified against the size and MD5 in the manifest before it is renamed into place.
# Re-running is safe: finished files are skipped, and interrupted large files resume at chunk granularity.

set -euo pipefail

SELF="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/$(basename "${BASH_SOURCE[0]}")"
ROOT="$(cd "$(dirname "$SELF")/.." && pwd)"
API="https://api.gdc.cancer.gov/data"
TOKEN_FILE="${GDC_TOKEN_FILE:-$HOME/.gdc/gdc-user-token.txt}"
CONNECTIONS="${GDC_CONNECTIONS:-16}"
CHUNK_MB="${GDC_CHUNK_MB:-64}"
CHUNK_BYTES=$((CHUNK_MB * 1048576))
PARALLEL_MIN_BYTES=$((${GDC_PARALLEL_MIN_MB:-256} * 1048576))
MAX_ATTEMPTS=30

die() { echo "ERROR: $*" >&2; exit 1; }

size_of() { if stat -f%z "$1" >/dev/null 2>&1; then stat -f%z "$1"; else stat -c%s "$1"; fi; }
md5_of()  { if command -v md5 >/dev/null 2>&1; then md5 -q "$1"; else md5sum "$1" | cut -d' ' -f1; fi; }
human()   { awk -v b="$1" 'BEGIN { if (b >= 1e9) printf "%.2f GB", b / 1e9; else if (b >= 1e6) printf "%.2f MB", b / 1e6; else printf "%d bytes", b }'; }

# Worker: fetch one byte range of one file and write it at its offset in the .pdl file.
# Invoked by xargs as: SELF --chunk ID PDL_FILE MARKS_DIR SIZE INDEX
chunk_worker() {
  local id="$1" pdl="$2" marks="$3" size="$4" idx="$5"
  local start=$((idx * CHUNK_BYTES)) end want token try rc tmp="$marks/tmp.$idx"
  end=$((start + CHUNK_BYTES - 1))
  [[ "$end" -lt "$size" ]] || end=$((size - 1))
  want=$((end - start + 1))
  token="$(tr -d '[:space:]' < "$TOKEN_FILE")"
  for try in 1 2 3 4 5 6 7 8; do
    rm -f "$tmp"
    rc=0
    printf 'header = "X-Auth-Token: %s"\n' "$token" | curl -K - -fsS \
      --connect-timeout 30 --speed-limit 10000 --speed-time 60 --max-filesize "$((want + 1))" \
      -r "$start-$end" -o "$tmp" "$API/$id" 2>/dev/null || rc=$?
    if [[ "$rc" -eq 0 && -f "$tmp" && "$(size_of "$tmp")" == "$want" ]]; then
      dd if="$tmp" of="$pdl" bs=1048576 seek=$((start / 1048576)) conv=notrunc 2>/dev/null
      rm -f "$tmp"
      : > "$marks/done.$idx"
      return 0
    fi
    sleep $((try * 5))
  done
  rm -f "$tmp"
  return 1
}

if [[ "${1:-}" == "--chunk" ]]; then
  shift
  chunk_worker "$@"
  exit $?
fi

MANIFEST="${1:-$ROOT/data/controlled_access/PanCan-Germline_Controlled_GDC-Manifest.txt}"
OUT_DIR="${2:-$ROOT/data/controlled_access}"

[[ -f "$MANIFEST" ]] || die "manifest not found: $MANIFEST"
[[ "$CHUNK_MB" =~ ^[0-9]+$ && "$CHUNK_MB" -ge 1 ]] || die "GDC_CHUNK_MB must be a whole number of MB"
mkdir -p "$OUT_DIR"

# Manifest columns (tab separated, with header): id filename md5 size.
# Process the smallest files first so a bad token fails fast, before the 28 GB VCF starts.
ENTRIES="$(tail -n +2 "$MANIFEST" | tr -d '\r' | awk -F'\t' 'NF >= 4' | sort -t "$(printf '\t')" -k4,4n)"
[[ -n "$ENTRIES" ]] || die "no entries found in $MANIFEST"

if [[ "${DRY_RUN:-0}" == "1" ]]; then
  echo "Dry run. Manifest: $MANIFEST"
  echo "Output dir: $OUT_DIR"
  echo "Token file: $TOKEN_FILE ($([[ -s "$TOKEN_FILE" ]] && echo present || echo MISSING))"
  while IFS=$'\t' read -r id name md5 size; do
    mode=serial
    [[ "$size" -ge "$PARALLEL_MIN_BYTES" ]] && mode="parallel x$CONNECTIONS, ${CHUNK_MB} MB chunks"
    echo "  $id  $name  $(human "$size")  [$mode]"
  done <<< "$ENTRIES"
  exit 0
fi

[[ -s "$TOKEN_FILE" ]] || die "token file missing or empty: $TOKEN_FILE
Get a token: log in at https://portal.gdc.cancer.gov with eRA Commons,
click your username (top right), choose 'Download token',
then move it to $TOKEN_FILE and run: chmod 600 $TOKEN_FILE"
TOKEN="$(tr -d '[:space:]' < "$TOKEN_FILE")"

refused_hint() {
  echo "GDC refused the request for $1 (HTTP 4xx)." >&2
  echo "Usual causes: token expired (they last 30 days), or your account is not authorized for TCGA (phs000178)." >&2
  echo "Check what you are authorized for at https://portal.gdc.cancer.gov/auth/user while logged in." >&2
}

fetch_serial() {
  local id="$1" name="$2" md5="$3" size="$4"
  local final="$OUT_DIR/$name" part="$OUT_DIR/$name.part"
  local attempt=0 have rc
  while :; do
    have=0
    [[ -f "$part" ]] && have="$(size_of "$part")"
    [[ "$have" -ge "$size" ]] && break

    attempt=$((attempt + 1))
    [[ "$attempt" -le "$MAX_ATTEMPTS" ]] || { echo "Gave up on $name after $MAX_ATTEMPTS attempts" >&2; return 1; }
    [[ "$attempt" -gt 1 ]] && echo "  retry $attempt, resuming from $(human "$have")"

    rc=0
    printf 'header = "X-Auth-Token: %s"\n' "$TOKEN" | curl -K - -fsS \
      --connect-timeout 30 --speed-limit 10000 --speed-time 120 \
      -C - -o "$part" "$API/$id" || rc=$?

    case "$rc" in
      0) ;;
      22) refused_hint "$name"; return 1 ;;
      33) echo "  server ignored the resume request, restarting $name from zero"
          rm -f "$part" ;;
      *) echo "  curl exit $rc, will retry" ;;
    esac
  done

  if [[ "$(size_of "$part")" != "$size" ]]; then
    echo "Size mismatch for $name: got $(size_of "$part"), expected $size. Left in place: $part" >&2
    return 1
  fi
  echo "  verifying MD5"
  if [[ "$(md5_of "$part")" != "$md5" ]]; then
    echo "MD5 mismatch for $name. Left in place for inspection: $part" >&2
    return 1
  fi
  mv "$part" "$final"
}

fetch_parallel() {
  local id="$1" name="$2" md5="$3" size="$4"
  local final="$OUT_DIR/$name" pdl="$OUT_DIR/$name.pdl" marks="$OUT_DIR/.$name.chunks"
  local n=$(((size + CHUNK_BYTES - 1) / CHUNK_BYTES))
  local pass i pid t0 elapsed done_now done_start

  mkdir -p "$marks"
  if [[ ! -f "$pdl" || "$(size_of "$pdl")" != "$size" ]]; then
    rm -f "$pdl" "$marks"/done.* "$marks"/tmp.*
    dd if=/dev/null of="$pdl" bs=1 seek="$size" 2>/dev/null
  fi

  echo "  $n chunks of ${CHUNK_MB} MB over $CONNECTIONS connections"
  for pass in 1 2 3 4 5; do
    : > "$marks/todo"
    for ((i = 0; i < n; i++)); do
      [[ -f "$marks/done.$i" ]] || echo "$i" >> "$marks/todo"
    done
    [[ -s "$marks/todo" ]] || break
    [[ "$pass" -gt 1 ]] && echo "  pass $pass: retrying $(wc -l < "$marks/todo" | tr -d ' ') failed chunks"

    done_start=$(find "$marks" -name 'done.*' | wc -l | tr -d ' ')
    xargs -n 1 -P "$CONNECTIONS" "$SELF" --chunk "$id" "$pdl" "$marks" "$size" < "$marks/todo" &
    pid=$!
    trap 'kill "$pid" 2>/dev/null || true; pkill -P "$pid" 2>/dev/null || true; echo "interrupted, re-run to resume" >&2; exit 130' INT TERM
    t0=$(date +%s)
    while kill -0 "$pid" 2>/dev/null; do
      sleep 30
      done_now=$(find "$marks" -name 'done.*' | wc -l | tr -d ' ')
      elapsed=$(($(date +%s) - t0))
      [[ "$elapsed" -gt 0 ]] && awk -v d="$done_now" -v n="$n" -v s="$done_start" -v c="$CHUNK_BYTES" -v t="$elapsed" \
        'BEGIN { printf "  %d/%d chunks (%.1f%%), %.2f MB/s this pass\n", d, n, 100 * d / n, (d - s) * c / t / 1e6 }'
    done
    wait "$pid" || true
    trap - INT TERM
  done

  done_now=$(find "$marks" -name 'done.*' | wc -l | tr -d ' ')
  if [[ "$done_now" -ne "$n" ]]; then
    echo "Only $done_now of $n chunks of $name completed. Re-run to resume. Likely causes: expired token or lost network." >&2
    return 1
  fi

  echo "  verifying MD5"
  if [[ "$(md5_of "$pdl")" != "$md5" ]]; then
    echo "MD5 mismatch for $name. Discarding the partial data so the next run starts clean." >&2
    rm -f "$pdl"; rm -rf "$marks"
    return 1
  fi
  mv "$pdl" "$final"
  rm -rf "$marks"
}

fetch() {
  local id="$1" name="$2" md5="$3" size="$4"
  local final="$OUT_DIR/$name"

  if [[ -f "$final" && "$(size_of "$final")" == "$size" && "$(md5_of "$final")" == "$md5" ]]; then
    echo "OK, already complete: $name"
    return 0
  fi

  echo "Downloading $name ($(human "$size"))"
  if [[ "$size" -ge "$PARALLEL_MIN_BYTES" ]]; then
    fetch_parallel "$id" "$name" "$md5" "$size" || return 1
  else
    fetch_serial "$id" "$name" "$md5" "$size" || return 1
  fi
  echo "OK: $name"
}

status=0
while IFS=$'\t' read -r id name md5 size; do
  fetch "$id" "$name" "$md5" "$size" || { status=1; break; }
done <<< "$ENTRIES"

[[ "$status" -eq 0 ]] && echo "All files downloaded and verified in $OUT_DIR"
exit "$status"
