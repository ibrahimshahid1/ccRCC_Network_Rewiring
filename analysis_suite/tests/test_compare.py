import io
import json

import numpy as np

from analysis_suite import compare


def classify(path, old, new, rtol=1e-9, atol=1e-12):
    return compare.classify(path, old.encode() if isinstance(old, str) else old,
                            new.encode() if isinstance(new, str) else new, rtol, atol)


def test_identical_bytes():
    assert classify("a.csv", "x,y\n1,2\n", "x,y\n1,2\n").verdict == "identical"


def test_csv_within_tolerance_and_beyond():
    old = "gene,hr\nPT,0.637100000000\n"
    assert classify("t.csv", old, "gene,hr\nPT,0.637100000001\n").verdict == "tolerance"
    result = classify("t.csv", old, "gene,hr\nPT,0.6372\n")
    assert result.verdict == "differs" and "0.6372" in result.detail
    assert classify("t.csv", old, "gene,hr\nPT,0.637100000001\n", rtol=0, atol=0).verdict == "differs"


def test_csv_formatting_only_and_shape_change():
    assert classify("t.csv", "a\n1.0\n", "a\n1\n").verdict == "metadata"
    assert classify("t.csv", "a\n1\n", "a\n1\n2\n").verdict == "differs"
    assert classify("t.csv", "a\n1\n", "b\n1\n").verdict == "differs"
    assert classify("t.csv", "a\nnan\n", "a\nNaN\n").verdict == "metadata"


def test_csv_text_cell_change():
    assert classify("t.csv", "label\nmixture\n", "label\nbenign\n").verdict == "differs"


def test_text_volatile_lines():
    old = "# d\n\nDate: 2026-11-05\nGit HEAD: e9af89c89eceb2eb2af77cbfc9093ff9390deef9 plus tree\nHR 0.637\n"
    new = "# d\n\nDate: 2026-11-18\nGit HEAD: d463f7a690fe0000000000000000000000000000 plus tree\nHR 0.637\n"
    assert classify("README.md", old, new).verdict == "metadata"
    assert classify("README.md", old, new.replace("0.637", "0.640")).verdict == "differs"


def test_text_sandbox_paths_are_normalised():
    old = "wrote /repo/results/x.csv\n"
    new = "wrote /runs/1/tree/results/x.csv\n"
    result = compare.compare_text(old.encode(), new.encode(), tree="/runs/1/tree", repo="/repo")
    assert result.verdict == "metadata"


def test_json_volatile_keys_numbers_and_values():
    old = json.dumps({"hr": 0.5882, "finished_at": "2026-11-06T01:00:00", "max_rss_gb": 0.53, "label": "sensitive"})
    new = json.dumps({"hr": 0.5882, "finished_at": "2026-11-18T16:00:00", "max_rss_gb": 0.44, "label": "sensitive"})
    assert classify("s.json", old, new).verdict == "metadata"
    assert classify("s.json", old, new.replace("0.5882", "0.58820000000001")).verdict == "tolerance"
    assert classify("s.json", old, new.replace("sensitive", "robust")).verdict == "differs"


def _npz(**arrays):
    buffer = io.BytesIO()
    np.savez(buffer, **arrays)
    return buffer.getvalue()


def test_npz_arrays():
    a = _npz(x=np.array([1.0, 2.0, np.nan]))
    assert classify("r.npz", a, _npz(x=np.array([1.0, 2.0, np.nan]))).verdict in ("identical", "metadata")
    assert classify("r.npz", a, _npz(x=np.array([1.0, 2.0 + 1e-13, np.nan]))).verdict == "tolerance"
    assert classify("r.npz", a, _npz(x=np.array([1.0, 2.1, np.nan]))).verdict == "differs"
    assert classify("r.npz", a, _npz(x=np.array([1.0, 2.0]))).verdict == "differs"


def test_binary_and_pdf():
    assert classify("f.pdf", b"%PDF-1 a", b"%PDF-1 b").verdict == "binary"


def test_verdict_rules():
    comp = compare.Comparison(rtol=1e-9, atol=1e-12)
    comp.groups["out"] = {"tracked": 2, "identical": 2, "untouched": 0}
    assert comp.verdict() == "reproduced"
    comp.files.append(compare.FileResult("out/a.csv", "tolerance"))
    assert comp.verdict() == "reproduced within tolerance"
    comp.files.append(compare.FileResult("out/b.csv", "differs"))
    assert comp.verdict() == "not reproduced"
    empty = compare.Comparison(rtol=0, atol=0)
    empty.groups["out"] = {"tracked": 3, "identical": 0, "untouched": 3}
    assert empty.verdict() == "no outputs rewritten"


def test_csv_text_cells_with_timings_are_metadata():
    old = "check,result\nA,2 passed in 0.18s\n"
    assert classify("m.csv", old, "check,result\nA,2 passed in 0.24s\n").verdict == "metadata"
    assert classify("m.csv", old, "check,result\nA,1 failed in 0.24s\n").verdict == "differs"


def test_readme_code_hash_section_is_metadata():
    old = "# d\n\nDate: 2026-11-05\n\n## Input SHA-256\n\n- `a.csv`: " + "a" * 64 + "\n"
    new = old + "\n## Code SHA-256\n\n- `x.py`: " + "b" * 64 + "\n"
    assert classify("README.md", old, new).verdict == "metadata"
    assert classify("README.md", old, new.replace("a" * 64, "c" * 64)).verdict == "differs"
