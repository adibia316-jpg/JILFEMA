"""The tablet copy (tablet/app) must match the JILFEMA code; rebuild with:  python tablet/build.py"""

import filecmp
import json
import os

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TABLET = os.path.join(ROOT, "tablet")


def test_tablet_copy_is_up_to_date():
    with open(os.path.join(TABLET, "app.json")) as fh:
        manifest = json.load(fh)
    for f in manifest["files"]:
        assert filecmp.cmp(os.path.join(ROOT, f), os.path.join(TABLET, "app", f), shallow=False), \
            f"tablet/app/{f} is out of date: run python tablet/build.py"
    source = {os.path.relpath(os.path.join(d, f), ROOT).replace(os.sep, "/")
              for d, _, fs in os.walk(os.path.join(ROOT, "jilfema")) for f in fs if f.endswith((".py", ".json", ".csv"))}
    missing = source - set(manifest["files"])
    assert not missing, f"not in the tablet copy: {sorted(missing)}: run python tablet/build.py"


if __name__ == "__main__":
    test_tablet_copy_is_up_to_date()
    print("passed: test_tablet_copy_is_up_to_date")
