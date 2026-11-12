"""Checks of JILFEMA's security rules. Run with:  python tests/test_security.py"""

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from jilfema import security as S  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def test_only_https_to_approved_sites():
    assert S.host_allowed("https://github.com/MassBank/MassBank-data/releases/latest/download/MassBank_NISTformat.msp")
    assert S.host_allowed("https://zenodo.org/records/1/files/a.csv")
    for bad in ("http://github.com/a.msp", "https://evil.example/a.msp", "https://github.com.evil.example/a.msp",
                "ftp://zenodo.org/a.csv", "file:///etc/passwd", "https://user@evil.example/github.com/a.msp"):
        assert not S.host_allowed(bad), bad


def test_downloads_refuse_programs_and_bad_names():
    import tempfile
    tmp = tempfile.mkdtemp()
    for url in ("https://github.com/x/setup.exe", "https://github.com/x/script.py", "http://github.com/x/a.msp"):
        try:
            S.download(url, tmp)
            raise AssertionError(f"must be refused: {url}")
        except S.DownloadRefused:
            pass
    assert "/" not in S.safe_name("https://github.com/a/..%2F..%2Fetc%2Fpasswd.msp")
    assert not S.safe_name("https://github.com/a/.hidden.msp").startswith(".")


def test_access_key():
    os.environ["JILFEMA_TOKEN"] = "k3y"
    try:
        assert S.token_required() and S.token_ok("k3y")
        assert not S.token_ok("k3Y") and not S.token_ok(None) and not S.token_ok("")
    finally:
        del os.environ["JILFEMA_TOKEN"]
    assert not S.token_required() and not S.token_ok("k3y")


def test_server_listens_on_this_computer_only():
    import launch
    assert launch.FLAGS["server.address"] == "127.0.0.1"
    assert launch.FLAGS["browser.gatherUsageStats"] is False and launch.FLAGS["server.enableXsrfProtection"]
    with open(os.path.join(ROOT, ".streamlit", "config.toml"), encoding="utf-8") as fh:
        cfg = fh.read()
    assert 'address = "localhost"' in cfg or 'address = "127.0.0.1"' in cfg
    assert "gatherUsageStats = false" in cfg


def test_launchers_use_the_secure_launcher():
    for f in ("start_mac.command", "start_mac_linux.sh"):
        with open(os.path.join(ROOT, f), encoding="utf-8") as fh:
            text = fh.read()
        assert "launch.py --browser" in text and "streamlit run" not in text, f
    with open(os.path.join(ROOT, "start_windows.bat"), encoding="utf-8") as fh:
        windows = fh.read()
    assert "python windows_setup.py" in windows and "streamlit run" not in windows
    # The Windows bootstrap's executable/arguments are exercised by test_windows_launcher.py.


if __name__ == "__main__":
    sys.path.insert(0, ROOT)
    for name, fn in list(globals().items()):
        if name.startswith("test_"):
            fn()
            print("passed:", name)
