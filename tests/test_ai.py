"""Checks of the JILFEMA AI wiring (no model needed): prompt contents, data summary, model files and their
verification. Run with:  python tests/test_ai.py
The quality of real answers depends on the model and is checked by hand (see the validation guide)."""

import os
import sys
import tempfile

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from jilfema import ai, security  # noqa: E402


def test_prompt_has_rules_help_and_data_summary_but_no_raw_rows():
    df = pd.DataFrame({"Lab": ["A", "B", "C"] * 4, "Result": np.arange(12) * 1.5, "Note": [None] * 12})
    msgs = ai.messages("How do I compare the labs?", df, "interlab", history=[{"role": "user", "text": "hi"}])
    system = msgs[0]["content"]
    assert msgs[0]["role"] == "system" and msgs[-1] == {"role": "user", "content": "How do I compare the labs?"}
    assert "Never invent" in system and "HELP EXCERPTS" in system and "Hypothesis tests" in system
    assert "Result: numeric, min 0, median 8.25, max 16.5" in system and "Note:" in system and "12 empty" in system
    assert "13.5" not in system  # individual values are not listed, only ranges
    assert ai.data_summary(None) == "No data loaded."


def test_model_files_are_verified():
    home = tempfile.mkdtemp()
    old_home, old_fetch, old_dl = os.environ.get("HOME"), security.fetch_json, security.download
    os.environ["HOME"] = home
    label = ai.DEFAULT
    content = b"GGUF fake model"
    import hashlib
    good = hashlib.sha256(content).hexdigest()
    try:
        def fake_fetch(url, max_bytes=0):
            assert url.startswith("https://huggingface.co/api/models/Qwen/")
            return [{"path": "qwen2.5-1.5b-instruct-q4_k_m.gguf", "lfs": {"size": len(content), "oid": sha}},
                    {"path": "qwen2.5-1.5b-instruct-q8_0.gguf", "lfs": {"size": 9, "oid": "x" * 64}}]

        def fake_download(url, folder, progress=None, max_bytes=0, allowed_ext=()):
            assert allowed_ext == (".gguf",) and url.endswith("q4_k_m.gguf")
            os.makedirs(folder, exist_ok=True)
            p = os.path.join(folder, os.path.basename(url))
            open(p, "wb").write(content)
            return p, hashlib.sha256(content).hexdigest()
        security.fetch_json, security.download = fake_fetch, fake_download
        sha = "0" * 64  # wrong checksum: refused and deleted
        try:
            ai.download(label)
            raise AssertionError("a file with a wrong checksum was accepted")
        except security.DownloadRefused:
            pass
        assert ai.local_path(label) is None
        sha = good
        path = ai.download(label)
        assert path and path.endswith("q4_k_m.gguf") and ai.local_path(label) == path
        ai.delete(label)
        assert ai.local_path(label) is None
    finally:
        security.fetch_json, security.download = old_fetch, old_dl
        if old_home is not None:
            os.environ["HOME"] = old_home


def test_model_hosts_are_https_only():
    assert security.host_allowed("https://huggingface.co/Qwen/x/resolve/main/a.gguf")
    assert security.host_allowed("https://cas-bridge.xethub.hf.co/abc")
    assert not security.host_allowed("http://huggingface.co/a.gguf")
    assert not security.host_allowed("https://huggingface.co.evil.com/a.gguf")


def test_streaming_with_a_stand_in_engine():
    class Fake:
        def create_chat_completion(self, messages, stream, **kw):
            assert stream and messages[0]["role"] == "system"
            for w in ["Use ", "a box ", "plot."]:
                yield {"choices": [{"delta": {"content": w}}]}
    assert "".join(ai.stream_answer(Fake(), ai.messages("which chart?"))) == "Use a box plot."


def test_long_prompts_are_shortened_to_fit_the_model():
    msgs = [{"role": "system", "content": ai.SYSTEM + "x" * 20000}] + \
        [{"role": "user", "content": "y" * 800}, {"role": "assistant", "content": "z" * 800}] * 2 + \
        [{"role": "user", "content": "the question"}]
    out = ai.fit_context(msgs, ctx_tokens=2048, reserve=500)
    assert out[-1]["content"] == "the question" and out[0]["content"].startswith(ai.SYSTEM)
    assert sum(len(m["content"]) for m in out) <= (2048 - 500) * 3.2 + 1


def test_processor_share_and_freeing_memory():
    import time
    import types
    created = []

    class Llama:
        def __init__(self, model_path, n_ctx, n_threads, verbose):
            created.append(n_threads)
    old = sys.modules.get("llama_cpp")
    sys.modules["llama_cpp"] = types.SimpleNamespace(Llama=Llama)
    try:
        n = os.cpu_count() or 2
        assert ai.threads_for(1.0) == max(1, n - 1) and ai.threads_for(0.25) == max(1, int(n * 0.25))
        ai.load("m.gguf", threads=2)
        ai.load("m.gguf", threads=2)
        assert created == [2] and ai.loaded()  # kept in memory, not loaded twice
        ai.unload_later(0.002)  # about 0.1 s
        time.sleep(0.6)
        assert not ai.loaded()
        ai.load("m.gguf", threads=1)
        ai.unload_later(0)
        assert ai.loaded()
        ai.unload()
        assert not ai.loaded()
    finally:
        if old is None:
            sys.modules.pop("llama_cpp", None)
        else:
            sys.modules["llama_cpp"] = old


def test_install_problems_are_explained():
    assert "no ready-made AI engine" in ai.install_problem("ERROR: No matching distribution found for llama-cpp-python")
    assert "internet connection" in ai.install_problem("Connection timed out")
    cmd = ai.install_command()
    assert "--only-binary=llama-cpp-python" in cmd and any("abetlen.github.io" in c for c in cmd)


if __name__ == "__main__":
    for name, fn in list(globals().items()):
        if name.startswith("test_"):
            fn()
            print("passed:", name)
