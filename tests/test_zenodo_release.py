"""scripts/zenodo_release.py against a local mock of the Zenodo deposit API: build, scan, upload as a draft, publish only when told to."""
import bz2
import gzip
import hashlib
import io
import json
import lzma
import re
import subprocess
import threading
import time
import zipfile
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path

import pytest
import zenodo_release as zr

ROOT = Path(__file__).resolve().parent.parent
PATIENT = "-".join(["TCGA", "ZZ", "9999"])  # assembled at run time so that this file never holds a barcode
FAKE_HOME = "/".join(["", "Users", "someone"])  # likewise, so that the release check never finds a local path in this file
TOKEN = "test-token-not-a-secret"


# ---------------------------------------------------------------------------------------------------------------------------------
# a mock of the parts of the Zenodo deposit API that the script uses
# ---------------------------------------------------------------------------------------------------------------------------------
class FakeZenodo:
    LICENSES = ("cc-by-4.0", "cc0-1.0")

    def __init__(self, doi_prefix="10.5281"):
        self.doi_prefix = doi_prefix
        self.depositions = {}
        self.next_id = 100
        self.fail = []              # list of (status, retry_after) returned once each, in order, for the next requests
        self.fail_on = []           # (method, path regex, status): the first request that matches is answered with the status, before any effect
        self.lose = []              # (method, path regex): the first request that matches takes effect, then the connection is dropped without an answer
        self.redirect = []          # (method, path regex, url): the first request that matches is answered with a redirect to the url
        self.corrupt_checksum = False
        self.report_reserved_doi = True
        self.reserved_override = {}  # deposition id -> the DOI that Zenodo claims to have reserved
        self.seen_auth = []
        self.seen_ua = []
        self.requests = []
        self.server = ThreadingHTTPServer(("127.0.0.1", 0), self._handler())
        self.base = f"http://127.0.0.1:{self.server.server_address[1]}"
        self.thread = threading.Thread(target=self.server.serve_forever, daemon=True)

    def __enter__(self):
        self.thread.start()
        return self

    def __exit__(self, *exc):
        self.server.shutdown()
        self.server.server_close()

    def reserved_doi(self, d):
        return self.reserved_override.get(d["id"], f"{self.doi_prefix}/zenodo.{d['id']}")

    def count(self, method, path_regex):
        return sum(1 for m, p in self.requests if m == method and re.fullmatch(path_regex, p))

    @staticmethod
    def take(rules, method, path):
        for i, rule in enumerate(rules):
            if rule[0] == method and re.fullmatch(rule[1], path):
                return rules.pop(i)
        return None

    def dep_json(self, d):
        meta = {**d["metadata"], **({"prereserve_doi": {"doi": self.reserved_doi(d), "recid": d["id"]}} if self.report_reserved_doi else {})}
        links = {"bucket": f"{self.base}/api/files/b{d['id']}", "html": f"{self.base}/deposit/{d['id']}", "publish": f"{self.base}/api/deposit/depositions/{d['id']}/actions/publish",
                 "record_html": f"{self.base}/records/{d['id']}"}
        if d.get("latest_draft"):
            links["latest_draft"] = f"{self.base}/api/deposit/depositions/{d['latest_draft']}"
        return {"id": d["id"], "state": d["state"], "submitted": d["state"] == "done", "metadata": meta, "doi": d.get("doi"),
                "files": [{"id": fid, "filename": n, "filesize": len(b), "checksum": hashlib.md5(b, usedforsecurity=False).hexdigest()} for fid, (n, b) in d["files"].items()],
                "links": links}

    def _handler(self):
        fake = self

        class H(BaseHTTPRequestHandler):
            def log_message(self, *a):  # noqa: V105 - called by http.server
                pass

            def _send(self, code, body=None, headers=None):
                if self._lose:                       # the effect has happened; the answer never arrives
                    self.close_connection = True  # noqa: V101 - read by http.server
                    return
                data = json.dumps(body).encode() if body is not None else b""
                self.send_response(code)
                for k, v in (headers or {}).items():
                    self.send_header(k, v)
                self.send_header("Content-Length", str(len(data)))
                self.end_headers()
                self.wfile.write(data)

            def _body(self):
                n = int(self.headers.get("Content-Length") or 0)
                return self.rfile.read(n) if n else b""

            def _route(self, method):
                fake.seen_auth.append(self.headers.get("Authorization"))
                fake.seen_ua.append(self.headers.get("User-Agent"))
                path = self.path.split("?")[0]
                fake.requests.append((method, path))
                body = self._body()
                self._lose = fake.take(fake.lose, method, path) is not None
                moved = fake.take(fake.redirect, method, path)
                if moved:
                    return self._send(302, None, {"Location": moved[2]})
                failed = fake.take(fake.fail_on, method, path)
                if failed:
                    return self._send(failed[2], {"message": "injected failure", "status": failed[2]}, {"Retry-After": "0"})
                if fake.fail:
                    code, retry = fake.fail.pop(0)
                    return self._send(code, {"message": "injected failure", "status": code}, {"Retry-After": str(retry)})
                if self.headers.get("Authorization") != f"Bearer {TOKEN}":
                    return self._send(401, {"message": "bad token", "status": 401})
                if method == "GET" and path == "/api/deposit/depositions":
                    return self._send(200, [fake.dep_json(d) for d in fake.depositions.values()])
                if method == "POST" and path == "/api/deposit/depositions":
                    fake.next_id += 1
                    d = {"id": fake.next_id, "state": "unsubmitted", "metadata": {}, "files": {}}
                    fake.depositions[d["id"]] = d
                    return self._send(201, fake.dep_json(d))
                m = re.fullmatch(r"/api/deposit/depositions/(\d+)(/.*)?", path)
                if m:
                    d = fake.depositions.get(int(m.group(1)))
                    sub = m.group(2) or ""
                    if d is None:
                        return self._send(404, {"message": "Deposition not found", "status": 404})
                    if method == "GET" and sub == "":
                        return self._send(200, fake.dep_json(d))
                    if method == "PUT" and sub == "":
                        meta = json.loads(body)["metadata"]
                        errors = [{"field": f"metadata.{k}", "message": "Missing data for required field."} for k in ("title", "upload_type", "creators", "description") if not meta.get(k)]
                        if meta.get("license") not in fake.LICENSES:
                            errors.append({"field": "metadata.license", "message": "Invalid license."})
                        if errors:
                            return self._send(400, {"message": "Validation error", "status": 400, "errors": errors})
                        d["metadata"] = meta
                        return self._send(200, fake.dep_json(d))
                    if method == "GET" and sub == "/files":
                        return self._send(200, fake.dep_json(d)["files"])
                    fm = re.fullmatch(r"/files/(.+)", sub)
                    if method == "DELETE" and fm:
                        d["files"].pop(fm.group(1), None)
                        return self._send(204)
                    if method == "POST" and sub == "/actions/publish":
                        if d["state"] == "done":
                            return self._send(400, {"message": "already published", "status": 400})
                        if not d["files"] or not d["metadata"]:
                            return self._send(400, {"message": "Validation error", "status": 400})
                        d["state"], d["doi"] = "done", fake.reserved_doi(d)
                        return self._send(202, fake.dep_json(d))
                    if method == "POST" and sub == "/actions/newversion":
                        fake.next_id += 1
                        nd = {"id": fake.next_id, "state": "inprogress", "metadata": dict(d["metadata"]), "files": dict(d["files"])}
                        fake.depositions[nd["id"]] = nd
                        d["latest_draft"] = nd["id"]
                        return self._send(201, fake.dep_json(d))
                bm = re.fullmatch(r"/api/files/b(\d+)/(.+)", path)
                if method == "PUT" and bm:
                    d = fake.depositions[int(bm.group(1))]
                    name = bm.group(2).replace("%20", " ")
                    fid = f"f{len(d['files']) + 1}-{name}"
                    d["files"][fid] = (name, body)
                    md5 = "0" * 32 if fake.corrupt_checksum else hashlib.md5(body, usedforsecurity=False).hexdigest()
                    return self._send(200, {"key": name, "size": len(body), "checksum": f"md5:{md5}"})
                return self._send(404, {"message": "no such route " + path, "status": 404})

            do_GET = lambda self: self._route("GET")        # noqa: E731, V107
            do_POST = lambda self: self._route("POST")      # noqa: E731, V107
            do_PUT = lambda self: self._route("PUT")        # noqa: E731, V107
            do_DELETE = lambda self: self._route("DELETE")  # noqa: E731, V107

        return H


# ---------------------------------------------------------------------------------------------------------------------------------
# fixtures: a tiny git repository and release data
# ---------------------------------------------------------------------------------------------------------------------------------
ANNOTATION = {"fastvep": "fastvep 0.6.1 sha256 abc", "fastvep repo commit": "d3ba803", "date": "2026-11-26T19:12:51Z", "max_ac": "200"}
PROVENANCE = {"counts": {"exported_alleles": 3, "gnomad_variants": 2, "carriers_bin": {"0": 1, "1-2": 2}, "scope": "all"}, "stage3_annotation": ANNOTATION}
TCGA_TSV = "variant_id_grch37\tgene\ttier\tcarriers_bin\n37:1:1:C:T\tBRCA1\tP/LP\t1-2\n37:1:2:C:T\tBRCA2\tVUS\t0\n"
GNOMAD_TSV = "id\tgene\ttier\tAC\tAN\nchr1:1:C:T\tBRCA1\tVUS\t3\t1000\n"
INPUT_NAME = "inputs.tsv"


@pytest.fixture(autouse=True)  # noqa: V103 - pytest calls it for every test
def hermetic(tmp_path, monkeypatch):
    """A synthetic cohort list (the short-id layer is active, as on the maintainer's machine), one synthetic exporter input, no network."""
    cohort = tmp_path / "cohort" / "samples.txt"
    cohort.parent.mkdir()
    cohort.write_text(PATIENT + "-10A-01W-0000-00\n")
    monkeypatch.setattr(zr.guard, "COHORT_LIST", cohort)
    inputs = tmp_path / "inputs"
    inputs.mkdir()
    (inputs / INPUT_NAME).write_bytes(b"input\n")
    monkeypatch.setattr(zr, "exporter_inputs", lambda: {INPUT_NAME: inputs / INPUT_NAME})
    monkeypatch.setenv("ZENODO_RELEASE_DEBUG", "1")   # an unexpected error shows its traceback in a test instead of the withheld message


def make_repo(tmp_path: Path) -> Path:
    repo = tmp_path / "repo"
    (repo / "submission").mkdir(parents=True)
    (repo / "results").mkdir()
    (repo / "README.md").write_text("project\n")
    (repo / "results" / "A1.tsv").write_text("gene\tn\nBRCA1\t5\n")
    (repo / "submission" / "manuscript.md").write_text("draft text\n")
    (repo / "submission" / "manuscript.template.md").write_text("draft template\n")
    (repo / "submission" / "DataS1.tsv").write_text("gene\tcarriers_bin\nBRCA1\t5+\n")
    # the superseded first version: a manuscript and a variant table from before the sanitization (exact carrier counts of 1)
    (repo / "archive" / "v1" / "manuscript").mkdir(parents=True)
    (repo / "archive" / "v1" / "results").mkdir()
    (repo / "archive" / "v1" / "manuscript" / "results.md").write_text("first draft\n")
    (repo / "archive" / "v1" / "results" / "A10_variant_evidence_main.tsv").write_text("id\tgene\tcarriers\tE_loh\n37:1:1:C:T\tBRCA1\t1\t1\n37:1:2:C:T\tBRCA2\t4\t0\n")
    for cmd in (["init", "-q"], ["config", "user.email", "t@example.org"], ["config", "user.name", "t"], ["add", "-A"], ["commit", "-q", "-m", "c"]):
        subprocess.run(["git", "-C", str(repo), *cmd], check=True)
    return repo


def head_of(repo: Path) -> str:
    return subprocess.run(["git", "-C", str(repo), "rev-parse", "HEAD"], capture_output=True, text=True, check=True).stdout.strip()


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write_provenance(d: Path, commit: str, dirty: bool = False, **changes) -> None:
    """provenance.json as analysis/A22 writes it for the tables in `d`; `changes` replace top-level keys (None removes one)."""
    prov = {**PROVENANCE, "git": {"commit": commit, "dirty": dirty}, "input_sha256": {INPUT_NAME: sha(d.parent / "inputs" / INPUT_NAME)},
            "output_sha256": {t: sha(d / t) for t in zr.TABLES if (d / t).is_file()}}
    for key, value in changes.items():
        if value is None:
            prov.pop(key, None)
        else:
            prov[key] = value
    (d / "provenance.json").write_text(json.dumps(prov))


def make_data(tmp_path: Path, tcga=TCGA_TSV, gnomad=GNOMAD_TSV, repo: Path | None = None, dirty: bool = False, commit: str | None = None, **changes) -> Path:
    """Release data as analysis/A22 writes it; `repo` (default: tmp_path/repo) gives the commit that the export claims, as the exporter records it."""
    d = tmp_path / "data"
    d.mkdir()
    exported = commit or head_of(repo or tmp_path / "repo")
    for name, text in ((zr.TABLES[0], tcga), (zr.TABLES[1], gnomad)):
        with gzip.open(d / name, "wt") as fh:
            fh.write(text)
    (d / "data_dictionary.tsv").write_text("file\tcolumn\tdescription\nx\ty\tz\n")
    write_provenance(d, exported, dirty, **changes)
    return d


def remake_data(tmp_path: Path, **kw) -> Path:
    """make_data again, after the previous data directory of the test was used up."""
    d = tmp_path / "data"
    if d.exists():
        for f in d.iterdir():
            f.unlink()
        d.rmdir()
    return make_data(tmp_path, **kw)


@pytest.fixture
def built(tmp_path):
    repo = make_repo(tmp_path)
    rel = zr.build("9.9.9", "HEAD", data_dir=make_data(tmp_path), release_dir=tmp_path / "release", root=repo)
    return rel, repo


@pytest.fixture
def metadata(tmp_path):
    p = tmp_path / "zenodo.json"
    p.write_text(json.dumps({"upload_type": "dataset", "title": "A title", "creators": [{"name": "Doe, Jane"}], "description": "<p>d</p>",
                             "access_right": "open", "license": "cc-by-4.0"}))
    return p


def client(fake, **kw):
    return zr.Zenodo(fake.base, TOKEN, sleep=lambda s: None, **kw)


# ---------------------------------------------------------------------------------------------------------------------------------
# build and check
# ---------------------------------------------------------------------------------------------------------------------------------
def test_build_makes_the_files_a_manifest_and_a_readme_that_cites_the_commit(built):
    rel, repo = built
    names = {p.name for p in zr.release_files(rel)}
    assert names == {"PanCanAtlasGermline2026-v9.9.9-source.zip", "README.md", "MANIFEST.sha256", "data_dictionary.tsv", "provenance.json", *zr.TABLES}
    commit = subprocess.run(["git", "-C", str(repo), "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip()
    readme = (rel / "README.md").read_text()
    assert commit in readme and "v9.9.9" in readme
    assert "fastvep 0.6.1" in readme and "d3ba803" in readme
    assert zr.check(rel) == []


def test_the_readme_has_one_sentence_per_line_and_no_em_dash(built):
    readme = (built[0] / "README.md").read_text()
    assert "\u2014" not in readme  # the em dash, written as an escape so that this file has none
    prose = [ln for ln in readme.splitlines() if ln and not ln.startswith(("#", "|", "`MANIFEST"))]
    assert prose and all(len(re.findall(r"[.!?](?:\s|$)", ln)) <= 1 or ln.startswith(("-", "*")) for ln in prose), "a prose line holds more than one sentence"


def test_the_source_archive_is_of_the_commit_and_leaves_out_the_whole_manuscript_folder(built):
    rel, _ = built
    with zipfile.ZipFile(rel / "PanCanAtlasGermline2026-v9.9.9-source.zip") as z:
        names = set(z.namelist())
    assert "PanCanAtlasGermline2026-v9.9.9/results/A1.tsv" in names and "PanCanAtlasGermline2026-v9.9.9/README.md" in names
    assert not any("/submission/" in n or "/archive/" in n or "manuscript" in n for n in names)    # text, supplemental data and scripts, and the first version
    readme = (rel / "README.md").read_text()
    assert "`submission/` directory" in readme and "`archive/` directory" in readme


def test_include_manuscript_keeps_the_folder(tmp_path):
    repo = make_repo(tmp_path)
    rel = zr.build("9.9.9", "HEAD", include_manuscript=True, data_dir=make_data(tmp_path), release_dir=tmp_path / "release", root=repo)
    with zipfile.ZipFile(rel / "PanCanAtlasGermline2026-v9.9.9-source.zip") as z:
        names = z.namelist()
    assert "PanCanAtlasGermline2026-v9.9.9/submission/manuscript.md" in names and "PanCanAtlasGermline2026-v9.9.9/submission/DataS1.tsv" in names
    assert "`submission/` directory" not in (rel / "README.md").read_text()
    assert not any("/archive/" in n for n in names)          # the first version is never released, not even with this option


def test_build_refuses_uncommitted_changes_and_a_missing_table(tmp_path):
    repo = make_repo(tmp_path)
    (repo / "results" / "A1.tsv").write_text("gene\tn\nBRCA1\t6\n")
    with pytest.raises(zr.ReleaseError, match="uncommitted"):
        zr.build("1.0.0", data_dir=make_data(tmp_path), release_dir=tmp_path / "release", root=repo)
    subprocess.run(["git", "-C", str(repo), "checkout", "-q", "--", "."], check=True)
    empty = tmp_path / "nodata"
    empty.mkdir()
    with pytest.raises(zr.ReleaseError, match="A22"):
        zr.build("1.0.0", data_dir=empty, release_dir=tmp_path / "release", root=repo)


def test_build_refuses_to_overwrite_without_force(built, tmp_path):
    rel, repo = built
    with pytest.raises(zr.ReleaseError, match="--force"):
        zr.build("9.9.9", data_dir=tmp_path / "data", release_dir=rel.parent, root=repo)
    zr.build("9.9.9", force=True, data_dir=tmp_path / "data", release_dir=rel.parent, root=repo)


def test_a_barcode_inside_the_source_archive_stops_the_build(tmp_path):
    repo = make_repo(tmp_path)
    (repo / "results" / "leak.tsv").write_text("gene\tx\nBRCA1\t" + PATIENT + "-10A-01W-0000-00\n")
    subprocess.run(["git", "-C", str(repo), "add", "-A"], check=True)
    subprocess.run(["git", "-C", str(repo), "commit", "-q", "-m", "leak"], check=True)
    with pytest.raises(zr.ReleaseError, match="leak.tsv: TCGA barcode"):
        zr.build("1.0.0", data_dir=make_data(tmp_path), release_dir=tmp_path / "release", root=repo)


@pytest.mark.parametrize("table", ["variant_id_grch37\tgene\tcohort_ac\n37:1:1:C:T\tBRCA1\t7\n",
                                   "variant_id_grch37\tgene\tcarriers_bin\n37:1:1:C:T\tBRCA1\t7\n"])
def test_exact_cohort_counts_in_a_data_table_stop_the_build(tmp_path, table):
    repo = make_repo(tmp_path)
    with pytest.raises(zr.ReleaseError, match="forbidden|outside"):
        zr.build("1.0.0", data_dir=make_data(tmp_path, tcga=table), release_dir=tmp_path / "release", root=repo)


def test_a_local_path_in_a_release_file_is_refused(built):
    rel, _ = built
    (rel / "provenance.json").write_text(json.dumps({"stack": f"{FAKE_HOME}/Projects/x/data"}))
    zr.write_manifest(rel)
    assert any("local path" in p for p in zr.check(rel))


def test_check_catches_a_changed_file_and_a_missing_manifest_entry(built):
    rel, _ = built
    (rel / "data_dictionary.tsv").write_text("file\tcolumn\tdescription\nchanged\ty\tz\n")
    assert any("does not match its SHA-256" in p for p in zr.check(rel))
    (rel / "extra.txt").write_text("hello\n")
    assert any("extra.txt is not in MANIFEST.sha256" in p for p in zr.check(rel))


# ---------------------------------------------------------------------------------------------------------------------------------
# token and metadata
# ---------------------------------------------------------------------------------------------------------------------------------
def test_token_comes_from_the_environment_then_a_private_file(tmp_path):
    assert zr.load_token(False, {"ZENODO_TOKEN": " abc \n"}, tmp_path) == "abc"
    assert zr.load_token(True, {"ZENODO_SANDBOX_TOKEN": "sbx"}, tmp_path) == "sbx"
    f = tmp_path / ".config" / "zenodo" / "token"
    f.parent.mkdir(parents=True)
    f.write_text("from-file\n")
    f.chmod(0o644)
    with pytest.raises(zr.ReleaseError, match="chmod 600"):
        zr.load_token(False, {}, tmp_path)
    f.chmod(0o600)
    assert zr.load_token(False, {}, tmp_path) == "from-file"
    with pytest.raises(zr.ReleaseError, match="ZENODO_SANDBOX_TOKEN") as e:
        zr.load_token(True, {}, tmp_path)
    assert "applications" in str(e.value)  # says where to create one


def test_the_client_refuses_plain_http_to_a_remote_host_and_other_hosts_for_the_token():
    with pytest.raises(zr.ReleaseError, match="HTTPS"):
        zr.Zenodo("http://zenodo.example.org", "t")
    z = zr.Zenodo("https://zenodo.org", "t")
    with pytest.raises(zr.ReleaseError, match="other than the Zenodo host"):
        z.request("GET", "https://evil.example.org/api/deposit/depositions")


def test_metadata_placeholders_and_missing_fields_are_refused(tmp_path, metadata):
    assert zr.load_metadata("1.0", metadata, today="2026-12-07")["publication_date"] == "2026-12-07"
    bad = json.loads(metadata.read_text())
    bad["creators"] = [{"name": "Doe"}]
    p = tmp_path / "b.json"
    p.write_text(json.dumps(bad))
    with pytest.raises(zr.ReleaseError, match="Family name"):
        zr.load_metadata("1.0", p)
    bad["creators"] = [{"name": "Doe, Jane"}]
    bad["description"] = "[TO COMPLETE: abstract]"
    p.write_text(json.dumps(bad))
    with pytest.raises(zr.ReleaseError, match="placeholder"):
        zr.load_metadata("1.0", p)
    del bad["license"]
    bad["description"] = "ok"
    p.write_text(json.dumps(bad))
    with pytest.raises(zr.ReleaseError, match="license"):
        zr.load_metadata("1.0", p)


def test_the_repository_metadata_file_is_valid():
    meta = json.loads((zr.METADATA).read_text())
    assert meta["upload_type"] == "dataset" and meta["access_right"] == "open" and meta["license"]
    assert zr.validate_metadata({**meta, "version": "1"}) == []


# ---------------------------------------------------------------------------------------------------------------------------------
# upload, publish
# ---------------------------------------------------------------------------------------------------------------------------------
def test_upload_makes_a_draft_with_every_file_and_never_publishes(built, metadata):
    rel, _ = built
    with FakeZenodo() as fake:
        st = zr.upload(rel, "9.9.9", client(fake), sandbox=True, metadata_path=metadata)
        d = fake.depositions[st["deposition_id"]]
        assert d["state"] == "unsubmitted" and not st["published"]
        assert {n for n, _ in d["files"].values()} == {p.name for p in zr.release_files(rel)}
        assert d["metadata"]["version"] == "9.9.9" and d["metadata"]["title"] == "A title"
        assert st["files"] == {"uploaded": 7, "kept": 0, "deleted": 0}
        assert not any(path.endswith("/actions/publish") for _, path in fake.requests)
        assert st["draft_url"].endswith(f"/deposit/{d['id']}")
    assert json.loads(zr.state_path(rel, True).read_text())["deposition_id"] == st["deposition_id"]
    assert not zr.state_path(rel, False).exists()  # the sandbox state is kept apart from production


def test_the_token_is_sent_only_as_a_bearer_header_with_a_generic_user_agent(built, metadata):
    rel, _ = built
    with FakeZenodo() as fake:
        zr.upload(rel, "9.9.9", client(fake), sandbox=True, metadata_path=metadata)
        assert set(fake.seen_auth) == {f"Bearer {TOKEN}"}
        assert set(fake.seen_ua) == {zr.USER_AGENT} and "@" not in zr.USER_AGENT
    assert TOKEN not in json.dumps([zr.state_path(rel, True).read_text(), (rel / "README.md").read_text()])


def test_a_second_upload_changes_nothing_and_a_changed_file_is_replaced(built, metadata):
    rel, _ = built
    with FakeZenodo() as fake:
        z = client(fake)
        first = zr.upload(rel, "9.9.9", z, sandbox=False, metadata_path=metadata)
        again = zr.upload(rel, "9.9.9", z, sandbox=False, metadata_path=metadata)
        assert again["deposition_id"] == first["deposition_id"] and again["files"] == {"uploaded": 0, "kept": 7, "deleted": 0}
        (rel / "data_dictionary.tsv").write_text("file\tcolumn\tdescription\nnew\ty\tz\n")
        zr.write_manifest(rel)
        third = zr.upload(rel, "9.9.9", z, sandbox=False, metadata_path=metadata)
        assert third["files"] == {"uploaded": 2, "kept": 5, "deleted": 2}   # the dictionary and the manifest changed
        d = fake.depositions[first["deposition_id"]]
        assert dict(d["files"].values())["data_dictionary.tsv"].endswith(b"new\ty\tz\n")


def test_a_file_that_is_no_longer_part_of_the_release_is_removed_from_the_draft(built, metadata):
    rel, _ = built
    with FakeZenodo() as fake:
        z = client(fake)
        st = zr.upload(rel, "9.9.9", z, sandbox=False, metadata_path=metadata)
        fake.depositions[st["deposition_id"]]["files"]["fx"] = ("stale.txt", b"old")
        again = zr.upload(rel, "9.9.9", z, sandbox=False, metadata_path=metadata)
        assert again["files"]["deleted"] == 1
        assert "stale.txt" not in {n for n, _ in fake.depositions[st["deposition_id"]]["files"].values()}


def test_a_corrupt_upload_is_detected_by_the_md5(built, metadata):
    rel, _ = built
    with FakeZenodo() as fake:
        fake.corrupt_checksum = True
        with pytest.raises(zr.ReleaseError, match="MD5"):
            zr.upload(rel, "9.9.9", client(fake), sandbox=False, metadata_path=metadata)


def test_a_wrong_token_stops_before_anything_is_created(built, metadata):
    rel, _ = built
    with FakeZenodo() as fake:
        with pytest.raises(zr.ReleaseError, match="HTTP 401"):
            zr.upload(rel, "9.9.9", zr.Zenodo(fake.base, "wrong", sleep=lambda s: None), sandbox=False, metadata_path=metadata)
        assert fake.depositions == {}


def test_rate_limits_and_server_errors_are_retried_then_succeed(built, metadata):
    rel, _ = built
    waits = []
    with FakeZenodo() as fake:
        fake.fail = [(429, 3), (503, 0), (502, 0)]
        z = zr.Zenodo(fake.base, TOKEN, sleep=waits.append)
        zr.upload(rel, "9.9.9", z, sandbox=False, metadata_path=metadata)
    assert waits[0] == 3 and len(waits) == 3                       # the Retry-After of the 429 is honored


def test_retries_give_up_and_the_message_names_the_status_not_the_token(built, metadata):
    rel, _ = built
    with FakeZenodo() as fake:
        fake.fail = [(500, 0)] * 10
        z = zr.Zenodo(fake.base, TOKEN, retries=2, sleep=lambda s: None)
        with pytest.raises(zr.ReleaseError) as e:
            zr.upload(rel, "9.9.9", z, sandbox=False, metadata_path=metadata)
    assert "HTTP 500" in str(e.value) and TOKEN not in str(e.value)


def test_validation_errors_from_zenodo_are_reported_with_their_fields(built, tmp_path):
    rel, _ = built
    p = tmp_path / "m.json"   # passes the local checks, but the license is not one that Zenodo knows
    p.write_text(json.dumps({"upload_type": "dataset", "title": "t", "creators": [{"name": "Doe, J"}], "description": "d", "access_right": "open", "license": "not-a-license"}))
    with FakeZenodo() as fake:
        with pytest.raises(zr.ReleaseError) as exc:
            zr.upload(rel, "9.9.9", client(fake), sandbox=False, metadata_path=p)
        assert "HTTP 400" in str(exc.value) and "metadata.license: Invalid license." in str(exc.value)
        # the draft exists and nothing was uploaded into it; the state remembers it
        assert list(fake.depositions) == [101] and fake.depositions[101]["files"] == {} and fake.depositions[101]["metadata"] == {}
        assert zr.load_state(rel, False)["deposition_id"] == 101
        z = client(fake)
        with pytest.raises(zr.ReleaseError, match=r"metadata\.title"):    # the client also reports the field of each error it gets directly
            z.request("PUT", "/api/deposit/depositions/101", json_body={"metadata": {"upload_type": "dataset", "license": "cc-by-4.0"}})


def test_publish_registers_the_doi_only_for_a_verified_draft(built, metadata):
    rel, _ = built
    with FakeZenodo() as fake:
        z = client(fake)
        st = zr.upload(rel, "9.9.9", z, sandbox=True, metadata_path=metadata)
        # the draft was altered on the server after the upload: publish must refuse
        fid = next(iter(fake.depositions[st["deposition_id"]]["files"]))
        name, _ = fake.depositions[st["deposition_id"]]["files"][fid]
        fake.depositions[st["deposition_id"]]["files"][fid] = (name, b"tampered")
        with pytest.raises(zr.ReleaseError, match="differs from the local release"):
            zr.publish(rel, "9.9.9", z, sandbox=True)
        assert fake.depositions[st["deposition_id"]]["state"] == "unsubmitted"
        zr.upload(rel, "9.9.9", z, sandbox=True, metadata_path=metadata)   # repairs the draft
        out = zr.publish(rel, "9.9.9", z, sandbox=True)
        assert out["published"] and out["doi"] == f"{fake.doi_prefix}/zenodo.{st['deposition_id']}"
        with pytest.raises(zr.ReleaseError, match="already published"):
            zr.publish(rel, "9.9.9", z, sandbox=True)
        with pytest.raises(zr.ReleaseError, match="already published"):
            zr.upload(rel, "9.9.9", z, sandbox=True, metadata_path=metadata)


def test_publish_needs_a_draft_and_a_rescan_and_the_version_to_match(built, metadata):
    rel, _ = built
    with FakeZenodo() as fake:
        z = client(fake)
        with pytest.raises(zr.ReleaseError, match="run upload first"):
            zr.publish(rel, "9.9.9", z, sandbox=False)
        st = zr.upload(rel, "9.9.9", z, sandbox=False, metadata_path=metadata)
        fake.depositions[st["deposition_id"]]["metadata"]["version"] = "1.2.3"
        with pytest.raises(zr.ReleaseError, match="version"):
            zr.publish(rel, "9.9.9", z, sandbox=False)
        fake.depositions[st["deposition_id"]]["metadata"]["version"] = "9.9.9"
        (rel / "provenance.json").write_text(json.dumps({"x": PATIENT + "-10A-01W-0000-00"}))
        zr.write_manifest(rel)
        with pytest.raises(zr.ReleaseError, match="nothing was published"):
            zr.publish(rel, "9.9.9", z, sandbox=False)


def test_a_new_version_is_a_new_build_uploaded_as_a_new_version_of_the_published_record(built, tmp_path, metadata):
    rel, repo = built
    with FakeZenodo() as fake:
        z = client(fake)
        first = zr.upload(rel, "9.9.9", z, sandbox=False, metadata_path=metadata)
        zr.publish(rel, "9.9.9", z, sandbox=False)
        # the same release cannot be uploaded again, and the message says what to do instead of asking for the flag it was just refused with
        for kw in ({}, {"new_version_of": first["deposition_id"]}):
            with pytest.raises(zr.ReleaseError, match="already published") as exc:
                zr.upload(rel, "9.9.9", z, sandbox=False, metadata_path=metadata, **kw)
            assert "build the next version first" in str(exc.value)
        rel2 = zr.build("9.9.10", "HEAD", data_dir=tmp_path / "data", release_dir=rel.parent, root=repo)
        new = zr.upload(rel2, "9.9.10", z, sandbox=False, new_version_of=first["deposition_id"], metadata_path=metadata)
        assert new["deposition_id"] != first["deposition_id"] and fake.depositions[new["deposition_id"]]["state"] == "inprogress"
        assert {n for n, _ in fake.depositions[new["deposition_id"]]["files"].values()} == {p.name for p in zr.release_files(rel2)}
        assert fake.depositions[new["deposition_id"]]["metadata"]["version"] == "9.9.10" and new["new_version_of"] == first["deposition_id"]
        # a rerun continues with that draft instead of starting another new version
        again = zr.upload(rel2, "9.9.10", z, sandbox=False, new_version_of=first["deposition_id"], metadata_path=metadata)
        assert again["deposition_id"] == new["deposition_id"] and fake.count("POST", r"/api/deposit/depositions/\d+/actions/newversion") == 1
        out = zr.publish(rel2, "9.9.10", z, sandbox=False)
        assert out["doi"] == f"{fake.doi_prefix}/zenodo.{new['deposition_id']}"


def test_a_second_new_version_draft_is_not_started_and_the_existing_one_is_named(built, tmp_path, metadata):
    rel, repo = built
    with FakeZenodo() as fake:
        z = client(fake)
        first = zr.upload(rel, "9.9.9", z, sandbox=False, metadata_path=metadata)
        zr.publish(rel, "9.9.9", z, sandbox=False)
        zr.build("9.9.10", "HEAD", data_dir=tmp_path / "data", release_dir=rel.parent, root=repo)
        rel3 = zr.build("9.9.11", "HEAD", data_dir=tmp_path / "data", release_dir=rel.parent, root=repo)
        draft = zr.upload(rel.parent / "9.9.10", "9.9.10", z, sandbox=False, new_version_of=first["deposition_id"], metadata_path=metadata)
        with pytest.raises(zr.ReleaseError, match=rf"--deposition-id {draft['deposition_id']}"):
            zr.upload(rel3, "9.9.11", z, sandbox=False, new_version_of=first["deposition_id"], metadata_path=metadata)


# ---------------------------------------------------------------------------------------------------------------------------------
# command line
# ---------------------------------------------------------------------------------------------------------------------------------
def test_publish_from_the_command_line_needs_yes_and_prints_the_draft_link(built, metadata, monkeypatch, capsys):
    rel, _ = built
    monkeypatch.setattr(zr, "RELEASE_DIR", rel.parent)
    monkeypatch.setattr(zr, "METADATA", metadata)
    monkeypatch.setenv("ZENODO_TOKEN", TOKEN)
    with FakeZenodo() as fake:
        assert zr.main(["upload", "--version", "9.9.9", "--base-url", fake.base]) == 0
        out = capsys.readouterr().out
        assert "nothing is published" in out and f"{fake.base}/deposit/" in out
        assert zr.main(["publish", "--version", "9.9.9", "--base-url", fake.base]) == 1
        assert "cannot be undone" in capsys.readouterr().err
        assert all(d["state"] != "done" for d in fake.depositions.values())
        assert zr.main(["publish", "--version", "9.9.9", "--base-url", fake.base, "--yes"]) == 0
        assert "DOI 10.5281/zenodo." in capsys.readouterr().out
        assert zr.main(["status", "--version", "9.9.9", "--base-url", fake.base]) == 0
        assert "state=done" in capsys.readouterr().out


def test_the_release_provenance_names_the_release_commit(built):
    rel, repo = built
    prov = json.loads((rel / "provenance.json").read_text())
    assert prov["release"] == {"version": "9.9.9", "commit": head_of(repo), "source_archive": "PanCanAtlasGermline2026-v9.9.9-source.zip"}
    assert prov["git"]["commit"] == head_of(repo) and prov["counts"]["exported_alleles"] == 3     # the exporter's own record is kept


def test_tables_exported_from_another_commit_or_a_dirty_tree_are_refused(tmp_path):
    repo = make_repo(tmp_path)
    with pytest.raises(zr.ReleaseError, match="rerun analysis/A22"):
        zr.build("1.0.0", data_dir=make_data(tmp_path, commit="0" * 40), release_dir=tmp_path / "release", root=repo)
    (tmp_path / "data" / "provenance.json").unlink()
    for f in (tmp_path / "data").iterdir():
        f.unlink()
    (tmp_path / "data").rmdir()
    with pytest.raises(zr.ReleaseError, match="uncommitted changes"):
        zr.build("1.0.0", data_dir=make_data(tmp_path, dirty=True), release_dir=tmp_path / "release", root=repo)
    # a dry run may bypass the check
    for f in (tmp_path / "data").iterdir():
        f.unlink()
    (tmp_path / "data").rmdir()
    zr.build("1.0.0", allow_dirty=True, data_dir=make_data(tmp_path, commit="0" * 40), release_dir=tmp_path / "release", root=repo)


def test_a_refused_rebuild_leaves_the_previous_release_untouched(built, tmp_path):
    rel, repo = built
    before = {p.name: p.read_bytes() for p in zr.release_files(rel)}
    bad = tmp_path / "bad_data"
    bad.mkdir()
    for f in (tmp_path / "data").iterdir():
        (bad / f.name).write_bytes(f.read_bytes())
    write_provenance(bad, "0" * 40)
    with pytest.raises(zr.ReleaseError, match="rerun analysis/A22"):
        zr.build("9.9.9", force=True, data_dir=bad, release_dir=rel.parent, root=repo)
    assert {p.name: p.read_bytes() for p in zr.release_files(rel)} == before


def test_the_readme_states_the_scope_and_what_a_candidate_is():
    files = {"README.md": "This description"}
    whole = {"counts": {"scope": "all", "exported_alleles": 124903, "exported_panel_alleles": 21495, "exported_other_alleles": 103408, "gnomad_variants": 973933},
             "stage3_annotation": ANNOTATION}
    text = zr.render_readme("2.0.0", "a" * 40, whole, files, False)
    assert "124,903 alleles: 21,495 in the 186 genes of the 2026 panel and 103,408 in other genes" in text
    assert "not a list of every variant of the cohort" in text and "`in_panel` is 0" in text
    panel_only = {"counts": {"scope": "panel", "exported_alleles": 21495, "exported_panel_alleles": 21495, "exported_other_alleles": 0}, "stage3_annotation": ANNOTATION}
    text = zr.render_readme("2.0.0", "a" * 40, panel_only, files, False)
    assert "21,495 alleles in the 186 genes of the 2026 panel" in text and "not a list of every variant" not in text


DOI = "10.5281/zenodo.24972888"


def test_the_doi_goes_into_the_readme_and_the_provenance_and_is_validated_before_anything_is_written(tmp_path):
    repo = make_repo(tmp_path)
    for bad in ("zenodo.24972888", "10.1234/zenodo.1", "10.5281/zenodo.", "https://doi.org/" + DOI, DOI + " "):
        with pytest.raises(zr.ReleaseError, match="not a Zenodo DOI"):
            zr.build("9.9.9", doi=bad, data_dir=make_data(tmp_path), release_dir=tmp_path / "release", root=repo)
        assert not (tmp_path / "release").exists()
        (tmp_path / "data").exists() and [f.unlink() for f in (tmp_path / "data").iterdir()] and (tmp_path / "data").rmdir()
    rel = zr.build("9.9.9", doi=DOI, data_dir=make_data(tmp_path), release_dir=tmp_path / "release", root=repo)
    readme = (rel / "README.md").read_text()
    assert f"The DOI of this record is `{DOI}`, https://doi.org/{DOI}." in readme
    assert f"Please cite this record by its DOI, {DOI}, and Huang et al." in readme
    assert json.loads((rel / "provenance.json").read_text())["release"]["doi"] == DOI
    assert zr.release_doi(rel) == DOI and zr.check(rel) == []


def test_without_a_doi_the_readme_does_not_name_one(built):
    rel, _ = built
    assert "The DOI of this record" not in (rel / "README.md").read_text() and zr.release_doi(rel) is None


@pytest.fixture
def built_with_doi(tmp_path):
    repo = make_repo(tmp_path)
    return zr.build("9.9.9", doi="10.5281/zenodo.101", data_dir=make_data(tmp_path), release_dir=tmp_path / "release", root=repo)


def test_a_release_that_names_a_doi_is_uploaded_only_into_the_draft_that_reserved_it(built_with_doi, metadata):
    rel = built_with_doi
    with FakeZenodo() as fake:
        z = client(fake)
        # no draft given: a new one would reserve another DOI, so nothing may be created
        with pytest.raises(zr.ReleaseError, match="--deposition-id"):
            zr.upload(rel, "9.9.9", z, sandbox=False, metadata_path=metadata)
        assert fake.depositions == {}
        z.request("POST", "/api/deposit/depositions", json_body={})        # the user's own draft; the mock gives it id 101 and DOI 10.5281/zenodo.101
        st = zr.upload(rel, "9.9.9", z, sandbox=False, deposition_id=101, metadata_path=metadata)
        assert st["deposition_id"] == 101 and fake.depositions[101]["state"] == "unsubmitted"


def test_a_draft_that_reserved_another_doi_is_refused_before_anything_is_uploaded(built_with_doi, metadata):
    rel = built_with_doi
    with FakeZenodo() as fake:
        z = client(fake)
        z.request("POST", "/api/deposit/depositions", json_body={})        # id 101: matches the README
        z.request("POST", "/api/deposit/depositions", json_body={})        # id 102: reserves 10.5281/zenodo.102
        with pytest.raises(zr.ReleaseError, match="reserved 10.5281/zenodo.102"):
            zr.upload(rel, "9.9.9", z, sandbox=False, deposition_id=102, metadata_path=metadata)
        assert fake.depositions[102]["files"] == {} and fake.depositions[102]["metadata"] == {}


def test_publishing_flags_a_doi_that_differs_from_the_readme(built_with_doi, metadata):
    rel = built_with_doi
    with FakeZenodo() as fake:
        z = client(fake)
        z.request("POST", "/api/deposit/depositions", json_body={})
        zr.upload(rel, "9.9.9", z, sandbox=False, deposition_id=101, metadata_path=metadata)
        fake.depositions[101]["doi"] = None
        original = fake.dep_json
        fake.dep_json = lambda d: {**original(d), "doi": "10.5281/zenodo.999"} if d["state"] == "done" else original(d)
        out = zr.publish(rel, "9.9.9", z, sandbox=False)
        assert out["readme_names_other_doi"] == "10.5281/zenodo.101"


def test_the_cli_builds_with_a_doi_and_rejects_a_bad_one(tmp_path, monkeypatch, capsys):
    repo = make_repo(tmp_path)
    monkeypatch.setattr(zr, "ROOT", repo)
    monkeypatch.setattr(zr, "RELEASE_DIR", tmp_path / "release")
    monkeypatch.setattr(zr, "DATA_DIR", make_data(tmp_path))
    assert zr.main(["build", "--version", "9.9.9", "--doi", "oops"]) == 1
    assert "not a Zenodo DOI" in capsys.readouterr().err
    assert zr.main(["build", "--version", "9.9.9", "--doi", DOI]) == 0
    assert "all checks passed" in capsys.readouterr().out


def _commit_file(repo: Path, name: str, text: str):
    f = repo / name
    f.parent.mkdir(parents=True, exist_ok=True)
    f.write_text(text)
    subprocess.run(["git", "-C", str(repo), "add", "-A"], check=True)
    subprocess.run(["git", "-C", str(repo), "commit", "-q", "-m", "add " + name], check=True)


@pytest.mark.parametrize("name,text,column", [
    ("results/leaky.tsv", "id\tgene\tcarriers\n37:1:1:C:T\tBRCA1\t1\n37:1:2:C:T\tBRCA2\t9\n", "carriers"),
    ("results/leaky.csv", "variant_id_grch38,n_carriers\nchr1:1:C:T,2\n", "n_carriers"),
    ("results/leaky_cohort.tsv", "hgvsp\tgene\tcohort_ac\np.Met1Val\tBRCA1\t1\n", "cohort_ac"),
])
def test_a_variant_table_with_an_exact_carrier_count_below_three_stops_the_build(tmp_path, name, text, column):
    repo = make_repo(tmp_path)
    _commit_file(repo, name, text)
    with pytest.raises(zr.ReleaseError, match=rf"exact counts of 1 or 2 in column '{column}'"):
        zr.build("1.0.0", data_dir=make_data(tmp_path), release_dir=tmp_path / "release", root=repo)


def test_binned_or_recurrent_counts_and_gene_level_counts_pass_the_audit(tmp_path):
    repo = make_repo(tmp_path)
    _commit_file(repo, "results/recurrent.tsv", "id\tgene\tcarriers\n37:1:1:C:T\tBRCA1\t3\n37:1:2:C:T\tBRCA2\t40\n")      # three or more is allowed
    _commit_file(repo, "results/binned.tsv", "id\tgene\tcarriers_bin\n37:1:1:C:T\tBRCA1\t1-2\n")                           # the bin is the policy
    _commit_file(repo, "results/genes.tsv", "gene\tcarriers\nBRCA1\t1\n")                                                    # no variant key: a gene-level count
    rel = zr.build("1.0.0", data_dir=make_data(tmp_path), release_dir=tmp_path / "release", root=repo)
    assert zr.check(rel) == []


def test_the_audit_looks_inside_the_source_archive_and_names_the_member(tmp_path):
    repo = make_repo(tmp_path)
    rel = zr.build("1.0.0", data_dir=make_data(tmp_path), release_dir=tmp_path / "release", root=repo)
    z = rel / "PanCanAtlasGermline2026-v1.0.0-source.zip"
    with zipfile.ZipFile(z, "a") as zf:
        zf.writestr("PanCanAtlasGermline2026-v1.0.0/results/late.tsv", "id\tcarriers\nv\t2\n")
    zr.write_manifest(rel)
    assert [p for p in zr.check(rel) if "late.tsv" in p] == [
        "PanCanAtlasGermline2026-v1.0.0-source.zip:PanCanAtlasGermline2026-v1.0.0/results/late.tsv: exact counts of 1 or 2 in column 'carriers' of a table of variants "
        "(1 cells); the policy gives counts below 3 as the bin 1-2"]


# ---------------------------------------------------------------------------------------------------------------------------------
# the exact-count audit works on content, not on names
# ---------------------------------------------------------------------------------------------------------------------------------
def audit_text(tmp_path, name, content, short=frozenset()):
    """The problems that the audit reports for one file, given as text or bytes."""
    path = tmp_path / "audited" / name
    path.parent.mkdir(exist_ok=True)
    path.write_bytes(content.encode() if isinstance(content, str) else content)
    return zr.audit_release([path], short)


SMALL = "{}: exact counts of 1 or 2 in column"
VARIANT_ROWS = "37:1:1:C:T\tBRCA1\t{}\n37:1:2:C:T\tBRCA2\t9\n"

# every shape that the name-based audit missed: any count column, with any content that holds a whole number
SHAPES = {
    "carrier_count": ("variant_id\tgene\tcarrier_count\n" + VARIANT_ROWS.format(1), "carrier_count"),
    "n_samples": ("variant_id\tgene\tn_samples\n" + VARIANT_ROWS.format(2), "n_samples"),
    "n_cases": ("id\tgene\tn_cases\n" + VARIANT_ROWS.format(1), "n_cases"),
    "ac": ("id\tgene\tac\n" + VARIANT_ROWS.format(1), "ac"),
    "count": ("id\tgene\tcount\n" + VARIANT_ROWS.format(2), "count"),
    "n_carriers_het": ("id\tgene\tn_carriers_het\n" + VARIANT_ROWS.format(1), "n_carriers_het"),
    "carriers (n)": ("id\tgene\tcarriers (n)\n" + VARIANT_ROWS.format(1), "carriers (n)"),
    "count with a share": ("id\tgene\tcarriers\n37:1:1:C:T\tBRCA1\t1 (0.01%)\n37:1:2:C:T\tBRCA2\t9 (0.09%)\n", "carriers"),
    "count over a total": ("id\tgene\tcarriers\n37:1:1:C:T\tBRCA1\t2/10389\n37:1:2:C:T\tBRCA2\t9/10389\n", "carriers"),
    "whole number written as a float": ("id\tgene\tcarriers\n37:1:1:C:T\tBRCA1\t1.0\n37:1:2:C:T\tBRCA2\t9.0\n37:1:3:C:T\tBRCA2\t\n", "carriers"),
    "bins with a stray exact count": ("id\tgene\tcarriers\n37:1:1:C:T\tBRCA1\t1-2\n37:1:2:C:T\tBRCA2\t2\n37:1:3:C:T\tBRCA2\t5+\n", "carriers"),
    "coordinates only": ("chrom\tpos\tref\talt\tn\n1\t100\tC\tT\t1\n1\t200\tC\tT\t7\n", "n"),
    "calls": ("id\tgene\tcalls\n" + VARIANT_ROWS.format(1), "calls"),
    "carriers_dual": ("id\tgene\tcarriers_dual\n" + VARIANT_ROWS.format(2), "carriers_dual"),
    "carriers_seg": ("id\tgene\tcarriers_seg\n" + VARIANT_ROWS.format(1), "carriers_seg"),
    "carriers_assayed": ("id\tgene\tcarriers_assayed\n" + VARIANT_ROWS.format(2), "carriers_assayed"),
    "somatic and biallelic observations": ("id\tgene\tsomatic_obs\n" + VARIANT_ROWS.format(1), "somatic_obs"),
    "trunc_carriers": ("id\tgene\ttrunc_carriers\n" + VARIANT_ROWS.format(1), "trunc_carriers"),
}
WRAPPERS = {
    "tsv": lambda t: ("a.tsv", t),
    "txt": lambda t: ("a.txt", t),
    "tab": lambda t: ("a.tab", t),
    "byte order mark": lambda t: ("a.tsv", "\ufeff" + t),
    "title and comment lines": lambda t: ("a.tsv", "Table 4. Variants of the panel genes\n# generated by a script\n\n" + t),
    "csv": lambda t: ("a.csv", t.replace("\t", ",")),
    "semicolon csv": lambda t: ("a.csv", t.replace("\t", ";")),
    "tsv.gz": lambda t: ("a.tsv.gz", gzip.compress(t.encode())),
    "text named tsv.gz": lambda t: ("a.tsv.gz", t),
    "tsv.bz2": lambda t: ("a.tsv.bz2", bz2.compress(t.encode())),
    "tsv.xz": lambda t: ("a.tsv.xz", lzma.compress(t.encode())),
    "gzip twice": lambda t: ("a.tsv.gz", gzip.compress(gzip.compress(t.encode()))),
    "zip": lambda t: ("a.zip", zipbytes({"deep/er/a.tsv": t})),
    "zip in zip": lambda t: ("a.zip", zipbytes({"in.zip": zipbytes({"a.tsv": t})})),
    "utf-16": lambda t: ("a.tsv", t.encode("utf-16")),
}


def zipbytes(members):
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED) as zf:
        for name, data in members.items():
            zf.writestr(name, data)
    return buf.getvalue()


@pytest.mark.parametrize("wrapper", WRAPPERS.values(), ids=WRAPPERS.keys())
@pytest.mark.parametrize("shape", SHAPES.values(), ids=SHAPES.keys())
def test_an_exact_count_below_three_is_found_in_every_shape_and_container(tmp_path, shape, wrapper):
    text, column = shape
    name, content = wrapper(text)
    problems = audit_text(tmp_path, name, content)
    assert len(problems) == 1 and f"exact counts of 1 or 2 in column '{column}'" in problems[0], problems


def test_columns_that_are_not_counts_of_the_cohort_pass(tmp_path):
    table = ("variant_id_grch37\tvariant_id_grch38\tgene\tposition\tin_panel\texon\tintron\tclinvar_stars\tn_evidence\tp_bonferroni\trevel\tn_hom\tcarriers_bin\tcalls\n"
             "37:1:5:C:T\tchr1:5:C:T\tBRCA1\t1\t1\t2/10\t\t1\t2\t1\t1\t2\t1-2\t3-4\n"
             "37:1:6:C:T\tchr1:6:C:T\tBRCA2\t2\t0\t\t1/9\t2\t1\t1\t0.5\t2\t3-4\t5+\n")
    problems = audit_text(tmp_path, "a.tsv", table)
    assert problems == [SMALL.format("a.tsv") + " 'n_hom' of a table of variants (2 cells); the policy gives counts below 3 as the bin 1-2"]  # only the one that is no exception
    # allele counts of the population reference are public: exempt in a table of gnomAD, a count of the cohort anywhere else
    gnomad = "id\tgene\tAC\tAN\tAC_afr\tnhomalt\nchr1:5:C:T\tBRCA1\t1\t1000\t2\t0\n"
    assert audit_text(tmp_path, "gnomad_panel.tsv", gnomad) == []
    flagged = audit_text(tmp_path, "cohort_panel.tsv", gnomad)
    assert [re.search(r"column '(\w+)'", p).group(1) for p in flagged] == ["AC", "AC_afr"]       # AN of 1000 and nhomalt of 0 are no counts of 1 or 2
    assert audit_text(tmp_path, "b.tsv", "id\tgene\tgnomad_ac\nchr1:5:C:T\tBRCA1\t1\n") == []


def test_tables_without_a_variant_column_and_text_that_is_not_a_table_are_not_audited(tmp_path):
    assert audit_text(tmp_path, "genes.tsv", "gene\tcarriers\tn_cases\nBRCA1\t1\t2\n") == []
    assert audit_text(tmp_path, "notes.txt", "The id of the variant was 1.\nIt was seen 2 times.\n") == []
    assert audit_text(tmp_path, "one.tsv", "id\n1\n2\n") == []                                  # one column: nothing to count with
    # the audit reads content, not names: a table in a file called readme.md is audited, the prose of a readme is not
    flagged = audit_text(tmp_path, "readme.md", "id\tcarriers\n1\t1\n")
    assert [re.search(r"column '(\w+)'", p).group(1) for p in flagged] == ["id", "carriers"]
    assert audit_text(tmp_path, "readme.md", "# Title\n\nA sentence with one tab\there, the number 1 and the number 2.\nAnother line.\n") == []


def test_a_table_whose_shape_is_not_clear_is_refused_not_skipped(tmp_path):
    # a header with fewer fields than its rows (here every row ends in a delimiter): the header would pass for a title line
    trailing = audit_text(tmp_path, "a.tsv", "id\tgene\teffect\tcarriers\n37:1:1:C:T\tBRCA1\tmissense variant\t1\t\n37:1:2:C:T\tBRCA2\tstop gained\t9\t\n")
    assert len(trailing) == 1 and "looks like the header of a table of variants" in trailing[0] and "cannot be audited" in trailing[0]
    # the same shape with cells that hold no spaces is read as a table of words: whole white-space separated lines have the header's width
    assert len(audit_text(tmp_path, "e.tsv", "id\tgene\tcarriers\n37:1:1:C:T\tBRCA1\t1\t\n37:1:2:C:T\tBRCA2\t9\t\n")) == 1
    ragged = audit_text(tmp_path, "b.tsv", "id\tgene\tcarriers\n37:1:1:C:T\tBRCA1\t1\textra\tmore\textra\n37:1:2:C:T\tBRCA2\n37:1:3:C:T\tBRCA2\t7\t7\t7\t7\n")
    assert len(ragged) == 1 and "looks like the header of a table of variants" in ragged[0]
    # a table of variants whose rows have more fields than its header is read by the parser, which refuses it; that is a refusal here too
    uneven = audit_text(tmp_path, "c.csv", "id,gene,carriers\n37:1:1:C:T,BRCA1,1\n37:1:2:C:T\n37:1:3:C:T,BRCA2,9,1,1\n37:1:4:C:T,BRCA2,8,1,1,1\n1\n")
    assert len(uneven) == 1 and "cannot be read as a table of variants" in uneven[0] and "cannot be audited" in uneven[0]
    # a table that does not list variants is not audited, however its rows look (quoted cells may run over several lines)
    assert audit_text(tmp_path, "g.csv", "a,b,c\n1,2,3\n1,2\n1,2,3,4\n1,2,3,4,5\n1\n") == []
    panel = 'gene\tclass\tmoi\ttumors\nABCB11\tNot classified\tAR\t"Hepatocellular carcinoma\nCholangiocarcinoma"\nACD\t\tAD\t1\n'
    assert audit_text(tmp_path, "gene_panel.tsv", panel) == []
    assert audit_text(tmp_path, "d.tsv", "Table 1. A title\tstill a title\nid\tgene\tcarriers\n37:1:1:C:T\tBRCA1\t9\n") == []     # a title line is not a header
    for name in ("calls.vcf", "x.bcf", "x.h5", "x.pkl", "x.sqlite", "x.npz"):
        problems = audit_text(tmp_path, name, "anything")
        assert len(problems) == 1 and "cannot read" in problems[0], name
    assert [p.split(": ", 1)[1] for p in audit_text(tmp_path, "a.zip", b"PK\x03\x04" + b"\x00" * 40)] == ["cannot be audited: cannot be read (zipfile.BadZipFile)"]


def test_source_code_and_prose_with_a_line_that_looks_like_a_header_are_not_refused(tmp_path):
    code = "import os\nfrom common import id, variant, gene\n\n\ndef f(a, b, c):\n    return a, b, c\n"
    assert audit_text(tmp_path, "module.py", code) == []
    assert audit_text(tmp_path, "notes.md", "# Notes\nThe columns are id, gene and carriers, in that order.\n\nA line, with, commas, in, it.\n") == []


def test_a_single_line_of_json_and_other_wide_texts_do_not_stall_the_audit_or_pass_as_tables(tmp_path):
    cells = ",".join(['"id"'] * 60_000)                          # a bundle written on one line: many separators and header names that repeat
    start = time.monotonic()
    assert audit_text(tmp_path, "bundle.json", '{"variants":[' + cells + "]}") == []
    assert audit_text(tmp_path, "bundle2.json", '{"variants":[' + ",".join(['"id"'] * 3000) + "]}") == []      # narrow enough to be a header, but it has no rows
    assert time.monotonic() - start < 30                         # such a line, read as the header of a table, took minutes
    assert audit_text(tmp_path, "empty.tsv", "id\tgene\tcarriers\n") == []                  # a header without rows has no counts
    wide = "\t".join(["id"] + [f"c{i}" for i in range(zr.MAX_COLUMNS + 5)]) + "\n" + "\t".join(["x"] * (zr.MAX_COLUMNS + 6)) + "\n"
    problems = audit_text(tmp_path, "wide.tsv", wide)            # a file that claims to be a table is refused when it is not one that can be read
    assert len(problems) == 1 and f"more than {zr.MAX_COLUMNS} fields" in problems[0] and "cannot be audited" in problems[0]
    assert audit_text(tmp_path, "wide.txt", wide) == []


def test_a_spreadsheet_and_a_parquet_table_of_variants_are_audited_too(tmp_path):
    pd = pytest.importorskip("pandas")
    pytest.importorskip("openpyxl")
    pytest.importorskip("pyarrow")
    frame = pd.DataFrame({"id": ["37:1:1:C:T", "37:1:2:C:T"], "gene": ["BRCA1", "BRCA2"], "carriers": [1, 9]})
    xlsx = io.BytesIO()
    with pd.ExcelWriter(xlsx, engine="openpyxl") as xl:
        pd.DataFrame([["Table 1. Variants"], [""]]).to_excel(xl, sheet_name="S", index=False, header=False)
        frame.to_excel(xl, sheet_name="S", index=False, startrow=2)
    problems = audit_text(tmp_path, "t.xlsx", xlsx.getvalue())
    assert len(problems) == 1 and "column 'carriers'" in problems[0]
    parquet = io.BytesIO()
    frame.to_parquet(parquet)
    problems = audit_text(tmp_path, "t.parquet", parquet.getvalue())
    assert len(problems) == 1 and "column 'carriers'" in problems[0]
    parquet = io.BytesIO()
    frame.assign(carriers=[3, 9]).to_parquet(parquet)
    assert audit_text(tmp_path, "t.parquet", parquet.getvalue()) == []


def test_count_audit_handles_chunks_missing_values_and_late_text(tmp_path):
    pd = pytest.importorskip("pandas")
    audit = zr.CountAudit(["id", "carriers", "score", "label"])
    audit.feed(pd.DataFrame({"id": ["a", "b"], "carriers": ["5", "NA"], "score": ["1", "2"], "label": ["x", "y"]}))
    audit.feed(pd.DataFrame({"id": ["c"], "carriers": ["1"], "score": ["0.5"], "label": ["z"]}))   # a decimal later on: score is not a count column
    assert audit.violations() == [("carriers", 1)]
    quiet = zr.CountAudit(["carriers"])
    quiet.feed(pd.DataFrame({"carriers": ["", "NA", ".", "3", "40", "1-2", "5+"]}))
    assert quiet.violations() == []
    assert zr.audit_frame(pd.DataFrame({"id": ["a"], "carriers": ["2"]}), "t") == [zr._small_message("t", "carriers", 1)]


# ---------------------------------------------------------------------------------------------------------------------------------
# parts of a group: the carriers of an allele with a tumor feature may be 1 or 2 when the allele has 3 or more carriers
# ---------------------------------------------------------------------------------------------------------------------------------
def audit_result_table(tmp_path, name, text):
    """The problems of a table that sits in a source archive as results/<name>, the way the release holds it."""
    return audit_text(tmp_path, "source.zip", zipbytes({f"PanCanAtlasGermline2026-v9.9.9/results/{name}": text}))


PART_TABLES = {
    "A5b_rppa_variant_main.tsv": ("variant_id\tgene\tcarriers\tn_loh\tn_cancers\tbeta\n"
                                  "37:1:1:C:T\tBRCA1\t3\t1\t2\t0.5\n37:1:2:C:T\tBRCA2\t9\t2\t1\t0.1\n37:1:3:C:T\tATM\t12\t0\t4\t0.2\n"),
    "A5b_variant_expression_main.tsv": ("variant_id\tgene\tcarriers\tn_loh\tn_cancers\n"
                                        "37:1:1:C:T\tBRCA1\t3-4\t1\t2\n37:1:2:C:T\tBRCA2\t5+\t2\t1\n37:1:3:C:T\tATM\t12\t0\t4\n"),
    "A4c_variant_second_hits_main.tsv": ("variant_id\tgene\tcarriers_seg\tloh_obs\tdel_loh\tcn_loh\tamp_loh\tn_cancers\tcarriers_dual\tsomatic_obs\tbiallelic_obs\n"
                                         "37:1:1:C:T\tBRCA1\t3\t1\t1\t0\t0\t2\t3\t1\t2\n"
                                         "37:1:2:C:T\tBRCA2\t9\t2\t0\t2\t0\t1\t\t\t\n"
                                         "37:1:3:C:T\tATM\t12\t0\t0\t0\t0\t4\t12\t0\t0\n"),
}


@pytest.mark.parametrize("name", PART_TABLES)
def test_a_part_of_a_group_of_three_or_more_may_be_one_or_two_in_the_tables_that_name_it(tmp_path, name):
    assert audit_result_table(tmp_path, name, PART_TABLES[name]) == []


@pytest.mark.parametrize("name", PART_TABLES)
def test_the_same_counts_are_refused_in_any_other_table_and_when_the_table_is_not_shown_as_results(tmp_path, name):
    text = PART_TABLES[name]
    other = audit_result_table(tmp_path, "A5b_other_variant_main.tsv", text)
    assert other and all("exact counts of 1 or 2 in column" in p for p in other)
    assert audit_text(tmp_path, name, text)                                                                       # a plain file: not shown as results/<name>
    assert audit_text(tmp_path, "source.zip", zipbytes({f"v/results/old/{name}": text}))                          # a deeper directory is another table
    assert audit_text(tmp_path, "source.zip", zipbytes({f"v/notresults/{name}": text}))


def test_parts_of_groups_are_chosen_by_the_name_under_which_the_table_is_shown():
    named = zr.GROUP_PARTS["A5b_rppa_variant_main.tsv"]
    assert zr.parts_of_groups("results/A5b_rppa_variant_main.tsv") == named
    assert zr.parts_of_groups("a.zip:v/results/A5b_rppa_variant_main.tsv") == named
    assert zr.parts_of_groups("A5b_rppa_variant_main.tsv") == {}
    assert zr.parts_of_groups("a.zip:v/results/x/A5b_rppa_variant_main.tsv") == {}
    assert zr.parts_of_groups("a.zip:v/results/A5b_rppa_variant_main.tsv.bak") == {}


@pytest.mark.parametrize("group,part,row,message", [
    ("2", "1", "37:1:1:C:T\tBRCA1\t2\t1\t2\n", "in column 'carriers'"),                       # the group itself is below 3: it is a count like any other
    ("", "1", "37:1:1:C:T\tBRCA1\t\t1\t2\n", "in 1 rows where 'carriers' does not show 3 or more"),   # a part without its group
    ("1-2", "1", "37:1:1:C:T\tBRCA1\t1-2\t1\t2\n", "in 1 rows where 'carriers' does not show 3 or more"),
    ("<3", "2", "37:1:1:C:T\tBRCA1\t<3\t2\t2\n", "in 1 rows where 'carriers' does not show 3 or more"),
    ("none", "1", "37:1:1:C:T\tBRCA1\tNA\t1\t2\n", "in 1 rows where 'carriers' does not show 3 or more"),
])
def test_a_part_is_refused_in_a_row_whose_group_does_not_show_three_or_more(tmp_path, group, part, row, message):
    text = "variant_id\tgene\tcarriers\tn_loh\tn_cancers\n" + row + "37:1:2:C:T\tBRCA2\t9\t0\t3\n"
    problems = audit_result_table(tmp_path, "A5b_rppa_variant_main.tsv", text)
    assert any(message in p for p in problems), problems


def test_a_part_without_its_group_column_is_audited_like_any_other_count(tmp_path):
    text = "variant_id\tgene\tn_loh\tn_cancers\n37:1:1:C:T\tBRCA1\t1\t2\n37:1:2:C:T\tBRCA2\t9\t3\n"
    problems = audit_result_table(tmp_path, "A5b_rppa_variant_main.tsv", text)
    assert sorted(re.search(r"column '(\w+)'", p).group(1) for p in problems) == ["n_cancers", "n_loh"]


def test_only_the_listed_parts_are_exempt_and_a_count_of_the_cohort_next_to_them_is_not(tmp_path):
    text = ("variant_id\tgene\tcarriers\tn_loh\tcalls\tcarriers_cn\n"
            "37:1:1:C:T\tBRCA1\t3\t1\t3\t3\n37:1:2:C:T\tBRCA2\t9\t0\t1\t2\n")
    problems = audit_result_table(tmp_path, "A5b_rppa_variant_main.tsv", text)
    assert sorted(re.search(r"column '(\w+)'", p).group(1) for p in problems) == ["calls", "carriers_cn"]


def test_parts_are_not_counted_in_text_columns_or_in_a_bin(tmp_path):
    text = ("variant_id\tgene\tcarriers\tn_loh\tn_cancers\n"
            "37:1:1:C:T\tBRCA1\t4\t1-2\tbreast\n37:1:2:C:T\tBRCA2\t9\t5+\tlung\n")
    assert audit_result_table(tmp_path, "A5b_rppa_variant_main.tsv", text) == []


def test_the_tables_of_results_that_hold_parts_of_groups_pass_the_audit(tmp_path):
    # the public tables as they are in the repository, in a source archive the way the release holds them; A2b gives its counts as bins
    members = {}
    for name in [*zr.GROUP_PARTS, "A2b_variant_fate.tsv"]:
        members[f"PanCanAtlasGermline2026-v9.9.9/results/{name}"] = (ROOT / "results" / name).read_bytes()
    assert audit_text(tmp_path, "source.zip", zipbytes(members)) == []


def test_the_audit_also_runs_on_the_data_tables_of_the_release(tmp_path):
    repo = make_repo(tmp_path)
    leaky = "variant_id_grch37\tgene\ttier\tcarriers_bin\tn_het\n37:1:1:C:T\tBRCA1\tP/LP\t1-2\t1\n"
    with pytest.raises(zr.ReleaseError, match=r"exact counts of 1 or 2 in column 'n_het'"):
        zr.build("1.0.0", data_dir=make_data(tmp_path, tcga=leaky), release_dir=tmp_path / "release", root=repo)
    quiet = zr.audit_release([tmp_path / "data" / zr.TABLES[1]], frozenset())
    assert quiet == [] and "AC" in GNOMAD_TSV                                                  # allele counts of gnomAD are public


# ---------------------------------------------------------------------------------------------------------------------------------
# what check() demands of the identifier guard
# ---------------------------------------------------------------------------------------------------------------------------------
def test_check_refuses_without_the_cohort_list_unless_told_so(built, tmp_path, monkeypatch, capsys):
    rel, _ = built
    monkeypatch.setattr(zr.guard, "COHORT_LIST", tmp_path / "absent" / "samples.txt")
    problems = zr.check(rel)
    assert len(problems) == 1 and "short-id layer" in problems[0] and "--no-cohort-list" in problems[0]
    assert "short-id layer inactive" in capsys.readouterr().out
    assert zr.check(rel, allow_no_cohort_list=True) == []
    assert "accepted with --no-cohort-list" in capsys.readouterr().out
    assert zr.check(rel, cohort_list=tmp_path / "cohort" / "samples.txt") == []               # a list given explicitly is used


def test_every_command_that_scans_refuses_without_the_cohort_list(built, metadata, tmp_path, monkeypatch, capsys):
    rel, repo = built
    monkeypatch.setattr(zr.guard, "COHORT_LIST", tmp_path / "absent" / "samples.txt")
    with pytest.raises(zr.ReleaseError, match="short-id layer"):
        zr.build("9.9.9", force=True, data_dir=tmp_path / "data", release_dir=rel.parent, root=repo)
    with FakeZenodo() as fake:
        with pytest.raises(zr.ReleaseError, match="nothing was uploaded"):
            zr.upload(rel, "9.9.9", client(fake), sandbox=False, metadata_path=metadata)
        assert fake.depositions == {}
        zr.upload(rel, "9.9.9", client(fake), sandbox=False, metadata_path=metadata, allow_no_cohort_list=True)
        with pytest.raises(zr.ReleaseError, match="nothing was published"):
            zr.publish(rel, "9.9.9", client(fake), sandbox=False)
        zr.publish(rel, "9.9.9", client(fake), sandbox=False, allow_no_cohort_list=True)
    monkeypatch.setattr(zr, "RELEASE_DIR", rel.parent)
    assert zr.main(["check", "--version", "9.9.9"]) == 1 and "short-id layer" in capsys.readouterr().out
    assert zr.main(["check", "--version", "9.9.9", "--no-cohort-list"]) == 0


def test_a_cohort_list_that_holds_a_fixture_identifier_stops_the_check(built, tmp_path):
    rel, _ = built
    cohort = tmp_path / "cohort" / "samples.txt"
    cohort.write_text(PATIENT + "-10A-01W-0000-00\n" + "-".join(["TCGA", "AA", "0001"]) + "-10A-01W-0000-00\n")
    problems = zr.check(rel)
    assert len(problems) == 1 and "test-fixture" in problems[0] and "AA-0001" not in problems[0]


def test_a_file_name_with_an_identifier_and_a_short_one_in_a_member_name_stop_the_check(built):
    rel, _ = built
    (rel / f"copy_of_{PATIENT}.txt").write_text("harmless\n")
    zr.write_manifest(rel)
    problems = zr.check(rel)
    assert any("TCGA barcode in a file name" in p for p in problems) and not any(PATIENT in p for p in problems)


def test_provenance_that_no_longer_matches_a_table_stops_the_check(built):
    rel, _ = built
    prov = json.loads((rel / "provenance.json").read_text())
    prov["output_sha256"][zr.TABLES[0]] = "0" * 64
    (rel / "provenance.json").write_text(json.dumps(prov))
    zr.write_manifest(rel)
    assert any(f"{zr.TABLES[0]} does not match its output_sha256" in p for p in zr.check(rel))


def test_a_local_path_in_a_member_of_the_source_archive_or_a_binary_file_is_found(built):
    rel, _ = built
    z = rel / "PanCanAtlasGermline2026-v9.9.9-source.zip"
    with zipfile.ZipFile(z, "a") as zf:
        zf.writestr("PanCanAtlasGermline2026-v9.9.9/docs/notes.md", f"see {FAKE_HOME}/Projects/x\n")
        zf.writestr("PanCanAtlasGermline2026-v9.9.9/docs/blob.bin", b"\x00\x01" + f"{FAKE_HOME}/y/".encode() + b"\xff")
    zr.write_manifest(rel)
    hits = [p for p in zr.check(rel) if "local path" in p]
    assert len(hits) == 2 and any("notes.md" in p for p in hits) and any("blob.bin" in p for p in hits)


def test_the_release_tooling_passes_its_own_audit_and_local_path_check():
    # the source archive holds these files, and the audit refuses a local path of the build machine anywhere in it (a docstring that named an
    # example home directory once made the tool fail its own check)
    names = ["scripts/zenodo_release.py", "scripts/check_no_case_identifiers.py", "analysis/A22_export_comprehensive_reclassification.py",
             "tests/test_zenodo_release.py", "tests/test_case_identifier_guard.py", "tests/test_public_release.py", "tests/test_release_hooks.py",
             ".zenodo.json", ".githooks/pre-commit", ".githooks/install.sh", ".github/workflows/privacy-guard.yml"]
    files = [ROOT / n for n in names]
    assert all(f.is_file() for f in files)
    assert zr.audit_release(files, frozenset()) == []


# ---------------------------------------------------------------------------------------------------------------------------------
# build: version, provenance, scope, excludes
# ---------------------------------------------------------------------------------------------------------------------------------
@pytest.mark.parametrize("version", ["", " ", ".", "..", "../x", "1.0", "v1.0.0", "1.0.0-rc1", "1.0.0/..", "1.0.0\n", " 1.0.0", "1.0.0 ", "1..0", "a.b.c", "1.0.0.0", "-1.0.0"])
def test_a_version_that_is_not_digits_is_refused_and_nothing_is_cleared(tmp_path, version, capsys):
    repo = make_repo(tmp_path)
    release = tmp_path / "release"
    (release / "data").mkdir(parents=True)
    (release / "data" / "keep.txt").write_text("the exported tables\n")
    (release / "1.0.0").mkdir()
    (release / "1.0.0" / "keep.txt").write_text("a built version\n")
    before = sorted(str(p.relative_to(release)) for p in release.rglob("*"))
    with pytest.raises(zr.ReleaseError, match="not a release version"):
        zr.build(version, force=True, data_dir=make_data(tmp_path), release_dir=release, root=repo)
    assert sorted(str(p.relative_to(release)) for p in release.rglob("*")) == before
    assert zr.main(["check", f"--version={version}"]) == 1                    # "--version=" also carries a value that starts with a dash
    assert "not a release version" in capsys.readouterr().err


def test_a_release_directory_that_is_a_link_elsewhere_is_never_cleared(tmp_path):
    repo = make_repo(tmp_path)
    release, elsewhere = tmp_path / "release", tmp_path / "elsewhere" / "precious"
    release.mkdir()
    elsewhere.mkdir(parents=True)
    (elsewhere / "keep.txt").write_text("not a release\n")
    (release / "9.9.9").symlink_to(elsewhere, target_is_directory=True)
    with pytest.raises(zr.ReleaseError, match="not a directory directly below"):
        zr.build("9.9.9", force=True, data_dir=make_data(tmp_path), release_dir=release, root=repo)
    assert (elsewhere / "keep.txt").read_text() == "not a release\n"


def test_the_version_is_checked_by_upload_and_publish_too(built, metadata):
    rel, _ = built
    with FakeZenodo() as fake:
        for call in (lambda: zr.upload(rel, "9.9", client(fake), sandbox=False, metadata_path=metadata), lambda: zr.publish(rel, "x", client(fake), sandbox=False)):
            with pytest.raises(zr.ReleaseError, match="not a release version"):
                call()
        assert fake.requests == []


def test_provenance_that_does_not_describe_the_tables_is_refused(tmp_path):
    repo = make_repo(tmp_path)
    head = head_of(repo)
    release = tmp_path / "release"
    cases = {
        "table changed after the export": (dict(), "does not match its output_sha256", lambda d: (d / zr.TABLES[1]).write_bytes(gzip.compress(b"id\tgene\nx\ty\n"))),
        "no output sums": (dict(output_sha256=None), "lists no output_sha256", None),
        "a table without a sum": (dict(output_sha256={zr.TABLES[0]: "0" * 64}), "does not list " + zr.TABLES[1], None),
        "a wrong sum": (dict(output_sha256={t: "0" * 64 for t in zr.TABLES}), "does not match its output_sha256", None),
        "no input sums": (dict(input_sha256=None), "lists no input_sha256", None),
        "an input that changed": (dict(input_sha256={INPUT_NAME: "0" * 64}), f"input {INPUT_NAME} changed after the export", None),
        "an input that is unknown": (dict(input_sha256={"other.tsv": "0" * 64}), "input other.tsv has no known location", None),
        "no annotation record": (dict(stage3_annotation=None), "lacks the annotation record", None),
        "an annotation record without the fastVEP commit": (dict(stage3_annotation={k: v for k, v in ANNOTATION.items() if k != "fastvep repo commit"}), "'fastvep repo commit'", None),
        "an annotation record with an empty date": (dict(stage3_annotation={**ANNOTATION, "date": " "}), "'date'", None),
        "no scope": (dict(counts={"exported_alleles": 3}), "does not say which scope", None),
    }
    for label, (changes, expected, tamper) in cases.items():
        data = remake_data(tmp_path, repo=repo, **changes)
        if tamper:
            tamper(data)
        with pytest.raises(zr.ReleaseError, match=re.escape(expected)):
            zr.build("1.0.0", data_dir=data, release_dir=release, root=repo)
        assert not release.exists(), label
    # an input that is not on this machine cannot be checked either
    data = remake_data(tmp_path, repo=repo)
    (tmp_path / "inputs" / INPUT_NAME).unlink()
    with pytest.raises(zr.ReleaseError, match="is not on this machine"):
        zr.build("1.0.0", data_dir=data, release_dir=release, root=repo)
    assert head


def test_the_readme_never_says_na_for_the_annotation(tmp_path):
    for missing in zr.REQUIRED_ANNOTATION_KEYS:
        with pytest.raises(zr.ReleaseError, match="lacks the annotation record"):
            zr.render_readme("1.0.0", "a" * 40, {"counts": {}, "stage3_annotation": {k: v for k, v in ANNOTATION.items() if k != missing}}, {}, False)
    assert "n/a" not in zr.render_readme("1.0.0", "a" * 40, PROVENANCE, {}, False)


def test_a_table_exported_for_the_panel_only_is_refused_unless_a_rehearsal_is_asked_for(tmp_path):
    repo = make_repo(tmp_path)
    panel = {"counts": {**PROVENANCE["counts"], "scope": "panel"}}
    with pytest.raises(zr.ReleaseError, match=r"--scope panel.*--allow-panel-scope"):
        zr.build("1.0.0", data_dir=make_data(tmp_path, **panel), release_dir=tmp_path / "release", root=repo)
    rel = zr.build("1.0.0", data_dir=remake_data(tmp_path, repo=repo, **panel), release_dir=tmp_path / "release", root=repo, allow_panel_scope=True)
    assert "in the 186 genes of the 2026 panel" in (rel / "README.md").read_text()


def test_the_command_line_has_the_flags_that_the_documentation_names(tmp_path, monkeypatch, capsys):
    repo = make_repo(tmp_path)
    monkeypatch.setattr(zr, "ROOT", repo)
    monkeypatch.setattr(zr, "RELEASE_DIR", tmp_path / "release")
    panel = {"counts": {**PROVENANCE["counts"], "scope": "panel"}}
    monkeypatch.setattr(zr, "DATA_DIR", make_data(tmp_path, **panel))
    assert zr.main(["build", "--version", "9.9.9"]) == 1 and "allow-panel-scope" in capsys.readouterr().err
    assert zr.main(["build", "--version", "9.9.9", "--allow-panel-scope"]) == 0


def test_untracked_files_do_not_make_the_tree_dirty_and_the_excludes_ignore_case(tmp_path):
    repo = make_repo(tmp_path)
    for name in ("Submission/notes.md", "ARCHIVE/old.md", "Archive/v1/x.tsv"):
        _commit_file(repo, name, "text\n")
    (repo / "scratch_notes.txt").write_text("an untracked file\n")                     # after the commits: _commit_file adds everything
    rel = zr.build("1.0.0", data_dir=make_data(tmp_path), release_dir=tmp_path / "release", root=repo)
    with zipfile.ZipFile(rel / "PanCanAtlasGermline2026-v1.0.0-source.zip") as z:
        names = z.namelist()
    assert not any(re.search(r"/(submission|archive)/", n.lower()) for n in names) and "PanCanAtlasGermline2026-v1.0.0/results/A1.tsv" in names
    assert not any("scratch_notes" in n for n in names)


# ---------------------------------------------------------------------------------------------------------------------------------
# the wording of the record
# ---------------------------------------------------------------------------------------------------------------------------------
def test_the_record_says_no_exact_count_of_carriers_below_three_and_calls_gnomad_a_population_reference(built):
    readme = (built[0] / "README.md").read_text()
    meta = json.loads(zr.METADATA.read_text())["description"]
    for text in (readme, meta):
        assert "no exact count of carriers below 3 for any allele" in text
        assert "can be 1 or 2" in text and "group of 3 or more" in text   # the parts of a group, which the audit allows in three tables
        assert "population reference" in text
        assert not re.search(r"\bcontrols?\b", text) and "no exact cohort allele count" not in text and "no exact count of the cohort" not in text
    assert "Exact cohort allele counts are withheld" not in readme
    # what the source archive ships agrees: exact counts only from three carriers on (the audit refuses anything else, see above), bins below
    assert zr.MIN_EXACT_COUNT == 3 and "3 carriers on" in readme


# ---------------------------------------------------------------------------------------------------------------------------------
# the Zenodo client
# ---------------------------------------------------------------------------------------------------------------------------------
def test_publish_rereads_the_deposition_and_refuses_unless_it_reserved_the_named_doi(built_with_doi, metadata):
    rel = built_with_doi
    with FakeZenodo() as fake:
        z = client(fake)
        z.request("POST", "/api/deposit/depositions", json_body={})
        zr.upload(rel, "9.9.9", z, sandbox=False, deposition_id=101, metadata_path=metadata)
        fake.reserved_override[101] = "10.5281/zenodo.999"          # Zenodo now says that the draft reserved another DOI
        with pytest.raises(zr.ReleaseError, match=r"names DOI 10.5281/zenodo.101, but deposition 101 reserved 10.5281/zenodo.999; nothing was published"):
            zr.publish(rel, "9.9.9", z, sandbox=False)
        fake.report_reserved_doi = False                              # or does not say
        with pytest.raises(zr.ReleaseError, match="cannot be confirmed; nothing was published"):
            zr.publish(rel, "9.9.9", z, sandbox=False)
        assert fake.depositions[101]["state"] == "unsubmitted" and fake.count("POST", r"/api/deposit/depositions/101/actions/publish") == 0
        fake.report_reserved_doi, fake.reserved_override = True, {}
        assert zr.publish(rel, "9.9.9", z, sandbox=False)["doi"] == "10.5281/zenodo.101"


def test_upload_refuses_when_it_cannot_confirm_the_named_doi(built_with_doi, metadata):
    rel = built_with_doi
    with FakeZenodo() as fake:
        z = client(fake)
        z.request("POST", "/api/deposit/depositions", json_body={})
        fake.report_reserved_doi = False
        with pytest.raises(zr.ReleaseError, match="cannot be confirmed; nothing was uploaded"):
            zr.upload(rel, "9.9.9", z, sandbox=False, deposition_id=101, metadata_path=metadata)
        assert fake.depositions[101]["files"] == {} and fake.depositions[101]["metadata"] == {}


def test_a_release_that_names_no_doi_is_not_held_to_one(built, metadata):
    rel, _ = built
    with FakeZenodo() as fake:
        fake.report_reserved_doi = False
        z = client(fake)
        zr.upload(rel, "9.9.9", z, sandbox=False, metadata_path=metadata)
        assert zr.publish(rel, "9.9.9", z, sandbox=False)["published"]


def test_the_draft_is_remembered_as_soon_as_it_exists_and_a_rerun_continues_with_it(built, metadata, tmp_path):
    rel, _ = built
    bad = tmp_path / "bad.json"
    bad.write_text(json.dumps({**json.loads(metadata.read_text()), "license": "not-a-license"}))
    with FakeZenodo() as fake:
        z = client(fake)
        with pytest.raises(zr.ReleaseError, match="HTTP 400"):                          # the metadata is rejected after the draft was made
            zr.upload(rel, "9.9.9", z, sandbox=False, metadata_path=bad)
        assert zr.load_state(rel, False)["deposition_id"] == 101 and list(fake.depositions) == [101]
        fake.fail_on.append(("PUT", r"/api/files/b101/.+", 500))
        fake.fail_on.append(("PUT", r"/api/files/b101/.+", 500))
        z0 = zr.Zenodo(fake.base, TOKEN, retries=1, sleep=lambda s: None)
        with pytest.raises(zr.ReleaseError, match="HTTP 500"):                           # a file upload fails for good
            zr.upload(rel, "9.9.9", z0, sandbox=False, metadata_path=metadata)
        assert list(fake.depositions) == [101]
        st = zr.upload(rel, "9.9.9", z, sandbox=False, metadata_path=metadata)         # the rerun uses the same draft
        assert st["deposition_id"] == 101 and list(fake.depositions) == [101] and not fake.count("POST", "/api/deposit/depositions") > 1


def test_a_post_that_failed_before_it_took_effect_is_repeated_once_the_draft_is_known_to_be_missing(built, metadata):
    rel, _ = built
    with FakeZenodo() as fake:
        fake.fail_on.append(("POST", "/api/deposit/depositions", 503))
        st = zr.upload(rel, "9.9.9", client(fake), sandbox=False, metadata_path=metadata)
        assert list(fake.depositions) == [st["deposition_id"]] and fake.count("POST", "/api/deposit/depositions") == 2   # one refused, one made


def test_a_lost_response_to_creating_a_draft_does_not_make_a_second_draft(built, metadata):
    rel, _ = built
    with FakeZenodo() as fake:
        fake.lose.append(("POST", "/api/deposit/depositions"))                      # the draft is made, the answer never arrives
        st = zr.upload(rel, "9.9.9", client(fake), sandbox=False, metadata_path=metadata)
        assert list(fake.depositions) == [101] and st["deposition_id"] == 101
        assert fake.count("POST", "/api/deposit/depositions") == 1                  # the reconciling GET found it, so there was no second POST


def test_a_lost_response_to_publishing_is_a_success_and_publish_is_not_sent_twice(built, metadata):
    rel, _ = built
    with FakeZenodo() as fake:
        z = client(fake)
        st = zr.upload(rel, "9.9.9", z, sandbox=False, metadata_path=metadata)
        fake.lose.append(("POST", r"/api/deposit/depositions/\d+/actions/publish"))
        out = zr.publish(rel, "9.9.9", z, sandbox=False)
        assert out["published"] and out["doi"] == f"{fake.doi_prefix}/zenodo.{st['deposition_id']}"
        assert fake.count("POST", r"/api/deposit/depositions/\d+/actions/publish") == 1
        assert zr.load_state(rel, False)["published"] is True


def test_a_lost_response_to_starting_a_new_version_does_not_start_two(built, tmp_path, metadata):
    rel, repo = built
    with FakeZenodo() as fake:
        z = client(fake)
        first = zr.upload(rel, "9.9.9", z, sandbox=False, metadata_path=metadata)
        zr.publish(rel, "9.9.9", z, sandbox=False)
        rel2 = zr.build("9.9.10", "HEAD", data_dir=tmp_path / "data", release_dir=rel.parent, root=repo)
        fake.lose.append(("POST", r"/api/deposit/depositions/\d+/actions/newversion"))
        new = zr.upload(rel2, "9.9.10", z, sandbox=False, new_version_of=first["deposition_id"], metadata_path=metadata)
        assert fake.count("POST", r"/api/deposit/depositions/\d+/actions/newversion") == 1
        assert sorted(fake.depositions) == [first["deposition_id"], new["deposition_id"]]


def test_a_rate_limited_post_waits_and_a_refused_one_is_not_repeated(built, metadata):
    rel, _ = built
    waits = []
    with FakeZenodo() as fake:
        z = zr.Zenodo(fake.base, TOKEN, sleep=waits.append)
        fake.fail_on.append(("POST", "/api/deposit/depositions", 429))                # Retry-After: 0 from the mock
        zr.upload(rel, "9.9.9", z, sandbox=False, metadata_path=metadata)
        assert len(waits) == 1 and list(fake.depositions) == [101]
        fake.fail_on.append(("PUT", "/api/deposit/depositions/101", 400))
        with pytest.raises(zr.ReleaseError, match="HTTP 400"):
            zr.upload(rel, "9.9.9", z, sandbox=False, metadata_path=metadata)
        assert fake.count("PUT", "/api/deposit/depositions/101") == 2                  # the first upload's, and the one that was refused: not repeated


def test_a_post_without_a_way_to_check_is_not_repeated_after_an_unclear_failure():
    with FakeZenodo() as fake:
        z = client(fake)
        fake.lose.append(("POST", "/api/deposit/depositions"))
        with pytest.raises(zr.ReleaseError, match="may have acted on it, so it is not repeated"):
            z.post("/api/deposit/depositions", json_body={})
        assert fake.count("POST", "/api/deposit/depositions") == 1 and len(fake.depositions) == 1
        # the methods that can be repeated safely are
        fake.fail_on.append(("GET", "/api/deposit/depositions", 502))
        assert z.request("GET", "/api/deposit/depositions")[0]["id"] == 101


def test_only_get_put_and_delete_are_retried_by_request():
    with FakeZenodo() as fake:
        z = client(fake)
        fake.fail_on.append(("POST", "/api/deposit/depositions", 502))
        with pytest.raises(zr.ReleaseError, match="HTTP 502"):
            z.request("POST", "/api/deposit/depositions", json_body={})
        assert fake.depositions == {} and fake.count("POST", "/api/deposit/depositions") == 1


def test_the_token_is_never_sent_to_another_host_after_a_redirect():
    with FakeZenodo() as fake, FakeZenodo() as elsewhere:
        z = client(fake)
        fake.redirect.append(("GET", "/api/deposit/depositions", f"{elsewhere.base}/api/deposit/depositions"))
        with pytest.raises(zr.ReleaseError, match="refusing a redirect"):
            z.request("GET", "/api/deposit/depositions")
        assert elsewhere.requests == [] and elsewhere.seen_auth == []
        # a redirect inside the same host is followed, and the token goes with it there and nowhere else
        z.request("POST", "/api/deposit/depositions", json_body={})
        fake.redirect.append(("GET", "/api/deposit/depositions/101", f"{fake.base}/api/deposit/depositions/101?x=1"))
        assert z.request("GET", "/api/deposit/depositions/101")["id"] == 101
        assert set(fake.seen_auth) == {f"Bearer {TOKEN}"} and elsewhere.seen_auth == []


def test_a_redirect_to_another_scheme_or_port_is_refused_too():
    with FakeZenodo() as fake:
        z = client(fake)
        port = fake.base.rsplit(":", 1)[1]
        fake.redirect.append(("GET", "/api/deposit/depositions", f"http://127.0.0.1:{int(port) + 1}/api/deposit/depositions"))
        with pytest.raises(zr.ReleaseError, match="refusing a redirect"):
            z.request("GET", "/api/deposit/depositions")
        fake.redirect.append(("GET", "/api/deposit/depositions", "https://zenodo.example.org/api/deposit/depositions"))
        with pytest.raises(zr.ReleaseError, match="refusing a redirect"):
            z.request("GET", "/api/deposit/depositions")


@pytest.mark.parametrize("token", ["abc def", "abc\ndef", "abc\tdef", "tok\u00e9n", "abc\x00def", "ab\u2028cd"])
def test_a_token_that_cannot_be_a_header_value_is_refused_without_being_shown(token, tmp_path, capsys):
    with pytest.raises(zr.ReleaseError) as exc:
        zr.load_token(False, {"ZENODO_TOKEN": "x" + token + "y"}, tmp_path)
    assert "abc" not in str(exc.value) and "def" not in str(exc.value) and "none is shown" in str(exc.value)
    f = tmp_path / "token"
    f.write_bytes(("secretpart1 secretpart2\n").encode())
    f.chmod(0o600)
    with pytest.raises(zr.ReleaseError) as exc:
        zr.load_token(False, {"ZENODO_TOKEN_FILE": str(f)}, tmp_path)
    assert "secretpart" not in str(exc.value)
    with pytest.raises(zr.ReleaseError) as exc:
        zr.Zenodo("https://zenodo.org", "x" + token + "y")
    assert "abc" not in str(exc.value)


def test_a_token_or_doi_that_ends_in_a_newline_or_holds_a_foreign_digit_is_refused():
    # "$" matches before a final newline and "\\d" matches the digits of other scripts: the patterns are matched whole and in ASCII
    for bad in ("abc\n", "abc\r\n", "abc ", "\tabc"):
        with pytest.raises(zr.ReleaseError, match="none is shown"):
            zr.check_token(bad, "ZENODO_TOKEN")
        with pytest.raises(zr.ReleaseError, match="none is shown"):
            zr.Zenodo("https://zenodo.org", bad)
    assert zr.check_token("abc", "ZENODO_TOKEN") == "abc"
    assert zr.load_token(False, {"ZENODO_TOKEN": "abc\n"}) == "abc"                      # the newline that a copied token or a token file ends in is stripped
    for bad in ("10.5281/zenodo.1\n", "10.5281/zenodo.", "10.5281/zenodo.1 ", "10.5281/zenodo." + chr(0x661), "doi:10.5281/zenodo.1", "10.1234/zenodo.1"):
        with pytest.raises(zr.ReleaseError, match="not a Zenodo DOI"):
            zr.build("1.0.0", doi=bad)
    assert zr.DOI_PATTERN.fullmatch("10.5281/zenodo.24972888") and zr.DOI_PATTERN.fullmatch("10.5072/zenodo.5")


def test_a_library_error_that_quotes_the_header_never_shows_the_token(monkeypatch, capsys):
    secret = "SECRETTOKENVALUE"
    z = zr.Zenodo("https://zenodo.org", secret, sleep=lambda s: None)

    def refuse(*a, **kw):
        raise ValueError(f"Invalid header value b'Bearer {secret}'")

    monkeypatch.setattr(z._opener, "open", refuse)
    with pytest.raises(zr.ReleaseError) as exc:
        z.request("GET", "/api/deposit/depositions")
    assert secret not in str(exc.value) and exc.value.__cause__ is None and exc.value.__suppress_context__
    # and the command line withholds the message of any other unexpected error
    monkeypatch.delenv("ZENODO_RELEASE_DEBUG")
    monkeypatch.setenv("ZENODO_TOKEN", secret)
    monkeypatch.setattr(zr, "load_token", lambda sandbox: (_ for _ in ()).throw(KeyError(secret)))
    assert zr.main(["status", "--version", "1.0.0"]) == 1
    err = capsys.readouterr().err
    assert secret not in err and "unexpected KeyError" in err


# ---------------------------------------------------------------------------------------------------------------------------------
# the documented order of use runs as written
# ---------------------------------------------------------------------------------------------------------------------------------
def documented_commands():
    """The commands of the 'Order of use' block in the docstring of scripts/zenodo_release.py, as (script, arguments) in the order of the text."""
    block = zr.__doc__.split("Order of use.", 1)[1].split("A later version", 1)[0]
    commands = []
    for line in block.splitlines():
        m = re.match(r"\s+python3 -I (\S+)\s*(.*?)\s*(?:#.*)?$", line)
        if m:
            commands.append((m.group(1), re.sub(r"<[^>]*>", "<id>", m.group(2)).split()))
    return commands


def test_the_documented_order_of_use_runs_as_written_against_the_mock(tmp_path, monkeypatch, capsys):
    repo = make_repo(tmp_path)
    monkeypatch.setattr(zr, "ROOT", repo)
    monkeypatch.setattr(zr, "RELEASE_DIR", tmp_path / "release")
    monkeypatch.setattr(zr, "DATA_DIR", make_data(tmp_path, repo=repo))
    meta = tmp_path / "zenodo.json"
    meta.write_text(json.dumps({"upload_type": "dataset", "title": "A title", "creators": [{"name": "Doe, Jane"}], "description": "<p>d</p>", "access_right": "open",
                                "license": "cc-by-4.0"}))
    monkeypatch.setattr(zr, "METADATA", meta)
    monkeypatch.setenv("ZENODO_TOKEN", TOKEN)
    monkeypatch.setenv("ZENODO_SANDBOX_TOKEN", TOKEN)
    commands = documented_commands()
    assert commands[0] == ("analysis/A22_export_comprehensive_reclassification.py", [])             # no flag: the default scope is the whole cohort
    assert {script for script, _ in commands[1:]} == {"scripts/zenodo_release.py"}
    steps = [args for _, args in commands[1:]]
    assert [a[0] for a in steps] == ["build", "upload", "upload", "build", "upload", "publish"] and {a[a.index("--version") + 1] for a in steps} == {"2.0.0"}

    def run(args, server=None):
        remote = ["--base-url", server.base] if server else []
        code = zr.main([*args, *remote])
        out = capsys.readouterr()
        return code, out.out, out.err

    with FakeZenodo(doi_prefix="10.5072") as sandbox, FakeZenodo() as production:
        production.next_id = 500                          # ids that differ between the two servers: the sandbox draft must never be used in production
        doi = draft = None
        for args in steps:
            args = [doi if a.endswith("zenodo.NNNNNNNN") else draft if a == "<id>" else a for a in args]
            assert None not in args
            server = None if args[0] == "build" else sandbox if "--sandbox" in args else production
            before = len(server.depositions) if server else 0
            code, out, err = run(args, server)
            assert code == 0, (args, err, out)
            if args[0] == "upload" and server is sandbox:
                assert len(sandbox.depositions) == 1 and "the draft reserved DOI 10.5072/zenodo.101" in out and not production.depositions
            elif args[0] == "upload" and draft is None:                                          # the DRAFT on zenodo.org
                assert len(production.depositions) == before + 1
                doi = re.search(r"the draft reserved DOI (10\.5281/zenodo\.\d+)", out).group(1)
                draft = re.search(r"draft (\d+) on ", out).group(1)
                assert doi == f"10.5281/zenodo.{draft}" and draft == "501"
                # the output says what the next two documented steps are, with the numbers filled in
                assert f"build --version 2.0.0 --doi {doi} --force" in out and f"upload --version 2.0.0 --deposition-id {draft}" in out
            elif args[0] == "upload":                                                            # the second upload, into the draft that reserved the DOI
                assert "uploaded 3, kept 4, deleted 3" in out                                  # README.md, provenance.json and MANIFEST.sha256 are replaced
                assert len(production.depositions) == 1
        assert [d["state"] for d in sandbox.depositions.values()] == ["unsubmitted"]               # the rehearsal stays a draft for ever
        final = production.depositions[501]
        assert final["state"] == "done" and final["doi"] == "10.5281/zenodo.501"
        readme = dict(final["files"].values())["README.md"].decode()
        assert "10.5281/zenodo.501" in readme and "10.5072" not in readme
        # a published version is never uploaded again
        code, out, err = run(["upload", "--version", "2.0.0"], production)
        assert code == 1 and "already published" in err and "build the next version first" in err
        # the later version of the documentation: a new build without a DOI, then the draft as a new version of the published record, then the DOI steps
        assert run(["build", "--version", "2.1.0"])[0] == 0
        code, out, err = run(["upload", "--version", "2.1.0", "--new-version-of", "501"], production)
        assert code == 0, err
        new = re.search(r"draft (\d+) on ", out).group(1)
        assert new != "501" and "uploaded 4, kept 3, deleted 4" in out                            # the new source archive in place of the inherited one, and the three files again
        new_doi = re.search(r"the draft reserved DOI (10\.5281/zenodo\.\d+)", out).group(1)
        assert run(["build", "--version", "2.1.0", "--doi", new_doi, "--force"])[0] == 0
        assert run(["upload", "--version", "2.1.0", "--deposition-id", new], production)[0] == 0
        assert run(["publish", "--version", "2.1.0", "--yes"], production)[0] == 0
        assert production.depositions[int(new)]["doi"] == new_doi and production.depositions[501]["doi"] == "10.5281/zenodo.501"
