"""Analysis templates: the settings of one page saved under a name (e.g. "Algae test OECD 201 — 3 parameters,
EC10/EC50, Williams") and applied again to new data in one click. Stored as small JSON files in
~/.jilfema/templates on a computer (session only on a tablet), and can be downloaded and shared."""

import datetime as dt
import json
import os
import re

from jilfema.state import portable
from jilfema.project import _dec, _enc

STORE = "_jilfema_kept_widgets"
PAGE_OF = "_jilfema_key_page"


def folder():
    return os.path.join(os.path.expanduser("~"), ".jilfema", "templates")


def page_settings(S, page):
    """The kept settings that belong to `page` (page name without its icon)."""
    pages = S.get(PAGE_OF, {})
    store = portable(S.get(STORE, {}))
    return {k: v for k, v in store.items() if pages.get(k) == page}


def make(S, page, name, note=""):
    from jilfema import __version__
    return {"name": name, "page": page, "note": note, "jilfema": __version__,
            "saved": dt.datetime.now().isoformat(timespec="seconds"), "settings": _enc(page_settings(S, page))}


def _safe(name):
    return re.sub(r"[^A-Za-z0-9 _-]+", "_", name).strip() or "template"


def save(tpl, path=None):
    path = path or folder()
    os.makedirs(path, exist_ok=True)
    f = os.path.join(path, _safe(tpl["name"]) + ".json")
    with open(f, "w", encoding="utf-8") as fh:
        json.dump(tpl, fh, ensure_ascii=False, indent=1)
    return f


def load_all(path=None):
    path = path or folder()
    out = []
    if os.path.isdir(path):
        for fn in sorted(os.listdir(path)):
            if fn.endswith(".json"):
                try:
                    out.append(parse(open(os.path.join(path, fn), encoding="utf-8").read()))
                except (OSError, ValueError):
                    continue
    return out


def parse(text):
    tpl = json.loads(text)
    if not isinstance(tpl, dict) or not {"name", "page", "settings"} <= set(tpl) or \
            not isinstance(tpl["settings"], dict):
        raise ValueError("This is not a JILFEMA template.")
    tpl["settings"] = {str(k): v for k, v in tpl["settings"].items()
                       if isinstance(v, (str, int, float, bool, list, dict)) or v is None}
    tpl["settings"] = portable(tpl["settings"])
    return tpl


def delete(name, path=None):
    f = os.path.join(path or folder(), _safe(name) + ".json")
    if os.path.exists(f):
        os.remove(f)


def apply(S, tpl, page_names=()):
    """Put the template's settings into the session and open its page."""
    settings = portable(_dec(tpl["settings"]))
    store = S[STORE] if STORE in S else {}
    for k, v in settings.items():
        store[k] = v
        try:
            S[k] = v
        except Exception:  # noqa: BLE001 - a widget that cannot be set from code
            pass
    S[STORE] = store
    full = [p for p in page_names if p.split(" ", 1)[-1] == tpl["page"]]
    if full:
        S["nav_page"] = full[0]
    return len(settings)
