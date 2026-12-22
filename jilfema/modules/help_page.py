"""❓ Help: ask a question, how to use every module, step-by-step workflows, and demo charts."""

import streamlit as st

from jilfema import help as H
from jilfema.common import EXAMPLES, show_fig

WORKFLOWS = "🧭 Step-by-step workflows"
GUIDE = "📘 Validation guide (full text)"


def _load_example(name):
    st.session_state["df"] = EXAMPLES[name]()
    st.session_state["data_name"] = name
    st.session_state["data_version"] = st.session_state.get("data_version", 0) + 1


def _open_section(section):
    st.session_state["help_section"] = section


def _go_to_page(page):
    st.session_state["nav_page"] = page


def ask_box():
    st.subheader("💬 Ask a question")
    q = st.text_input("Type your question", key="help_ask",
                      placeholder="e.g. How do I get EC50 for Daphnia?  ·  What is the LOD?  ·  Predict metabolites")
    st.caption("Answers come from JILFEMA's own help (searched on this device, no internet, no AI service).")
    if not q.strip():
        return
    hits = H.ask(q, top=4)
    if not hits:
        st.info("No answer found. Try other words (e.g. the method name: EC50, LOD, PCA, half-life, MRM…), or "
                "browse the sections below.")
        return
    pages = st.session_state.get("_page_names", [])
    for n, (score, title, section, text, kind) in enumerate(hits):
        box = st.success if n == 0 else st.container(border=True).info
        label = {"faq": "Answer", "help": "From the help", "workflow": "Workflow",
                 "guide": "From the validation guide"}[kind]
        box(f"**{label}: {title}**  \n{text}" + (f"\n\n*Section: {section}*" if kind != "faq" else
                                                 f"\n\n*More in: {section}*"))
        c1, c2, _ = st.columns([1, 1, 2])
        c1.button("📖 Open this help section", key=f"ask_open_{n}", on_click=_open_section,
                  args=(section if section in H.TOPICS or section == WORKFLOWS else
                        GUIDE if kind == "guide" else "🚀 Getting started",))
        if section in pages:
            c2.button(f"➡️ Go to {section}", key=f"ask_go_{n}", on_click=_go_to_page, args=(section,))
        if n == 0 and len(hits) > 1:
            st.caption("Other matches:")


MODES = ["💬 Chat & suggestions (offline assistant)", "📚 Browse the help & demo charts", "🔎 Quick search",
         "❔ Questions & what to try", "🌐 Translations (languages)"]


def _memory():
    from jilfema import assistant as A
    from jilfema.platform import IS_BROWSER
    keep = st.session_state.get("help_mem_on", True) and not IS_BROWSER
    path = A.default_memory_path() if keep else None
    mem = st.session_state.get("_help_memory")
    if mem is None or mem.path != path:
        old = mem.items if mem is not None else []
        mem = A.Memory(path)
        if not mem.items and old:
            mem.items = list(old)
        st.session_state["_help_memory"] = mem
    return mem


def _chat_send(text, df=None):
    """Queue a question; it is answered while the page is drawn (so an AI answer can appear as it is written)."""
    st.session_state["_help_queue"] = text


def _ai_ready():
    from jilfema import ai
    return ai.ready_path(st.session_state)


def _answer(text, df):
    from jilfema import activity, ai
    from jilfema import assistant as A
    S = st.session_state
    chat = S.setdefault("help_chat", [])
    ctx = S.setdefault("help_chat_ctx", {})
    history = list(chat)
    r = A.reply(text, ctx, df, _memory())
    chat.append({"role": "user", "text": text})
    with st.chat_message("user"):
        st.markdown(text)
    path = _ai_ready()
    simple = A.NEXT.search(text) or (A.GREETING.search(text) and len(text.split()) <= 4) or A.RECENT.search(text)
    if path and not simple:
        with st.chat_message("assistant"):
            try:
                share = ai.CPU_SHARES.get(S.get("help_ai_cpu"), 1.0)
                with st.spinner("Loading JILFEMA AI…" if not ai.loaded() else "Thinking…"):
                    llm = ai.load(path, threads=ai.threads_for(share))
                msgs = ai.messages(text, df, S.get("data_name", ""), history, r["text"],
                                   S.get("_log_page", ""))
                answer = st.write_stream(ai.stream_answer(llm, msgs))
                ai.unload_later(S.get("help_ai_idle", 10))
                r = {**r, "rule_text": r["text"], "text": answer, "ai": True, "online": False}
                activity.log("AI question", text[:200])
            except Exception as e:  # noqa: BLE001 - fall back to the offline assistant
                r = {**r, "text": r["text"] + f"\n\n*(JILFEMA AI could not answer: {e})*"}
    from jilfema import setup as SU
    if df is not None and SU.is_request(text):
        llm = None
        if path:
            try:
                llm = ai.load(path, threads=ai.threads_for(ai.CPU_SHARES.get(S.get("help_ai_cpu"), 1.0)))
            except Exception:  # noqa: BLE001 - the rules still make a proposal
                llm = None
        plan = SU.propose(text, df, llm)
        if plan:
            r = {**r, "setup": plan, "online": False}
    if r.get("online"):
        r["question"] = A.online_question(text, df)
    chat.append({"role": "assistant", **r})
    del chat[:-60]


def _apply_setup(plan):
    from jilfema import setup as SU
    SU.apply(st.session_state, plan, st.session_state.get("_page_names", []))


def _chat_action(action):
    S = st.session_state
    S["nav_page"] = action["page"]
    for k, v in (action.get("extra") or {}).items():
        S[k] = v
    if action.get("key") and action.get("value"):
        S[action["key"]] = action["value"]


def _chat_clear():
    st.session_state["help_chat"] = []
    st.session_state["help_chat_ctx"] = {}


def _forget():
    _memory().clear()


def chat(df):
    from jilfema import assistant as A
    from jilfema.platform import IS_BROWSER
    S = st.session_state
    st.subheader("💬 Chat & suggestions")
    st.caption("Ask how to do something, what to try when something does not work, which chart or test to use, or "
               "*what can I do with my data?* The assistant works **offline** from JILFEMA's own help and looks at "
               "the column names of the data you loaded; nothing is sent anywhere. When it has no answer it writes "
               "the question for you to copy and ask online.")
    c1, c2, c3 = st.columns([2, 1, 1])
    c1.checkbox("Remember my questions on this computer" + (" (this session only in the WebAssembly version)" if IS_BROWSER else ""),
                True, key="help_mem_on", help="Stored in ~/.jilfema/assistant_memory.json on this computer only, to "
                "suggest related topics. Untick to keep them for this session only.")
    c2.button("🧹 Clear the chat", key="help_chat_clear", on_click=_chat_clear)
    c3.button("🗑️ Forget my questions", key="help_forget", on_click=_forget)
    mem = _memory()
    ai_settings()
    prompt = st.chat_input("Ask a question…  e.g. my EC50 fit fails · which chart for my data · next", key="help_chat_in")
    if prompt:
        S["_help_queue"] = prompt
    history = S.get("help_chat", [])
    queued = S.pop("_help_queue", None)
    if queued:
        for m in history:  # earlier turns first, then the new answer appears below them
            with st.chat_message(m["role"]):
                st.markdown(m["text"])
        _answer(queued, df)
        st.rerun()
    if not history:
        with st.chat_message("assistant"):
            st.markdown("Hello! What would you like to do?" + (" Based on your earlier questions:" if mem.items else ""))
            starters = (mem.suggestions(2) + A.STARTERS)[:6]
            cols = st.columns(2)
            for i, q in enumerate(starters):
                cols[i % 2].button(q, key=f"help_start_{i}", on_click=_chat_send, args=(q, df),
                                   width="stretch")
        if mem.items:
            with st.expander(f"🕘 Your recent questions ({len(mem.items)} remembered)"):
                for i, d in enumerate(mem.recent(8)):
                    st.button(f"{d['q']}  ·  {d['t']}", key=f"help_recent_{i}", on_click=_chat_send,
                              args=(d["q"], df))
        return
    for n, m in enumerate(history):
        with st.chat_message(m["role"]):
            st.markdown(m["text"])
            if m["role"] != "assistant":
                continue
            if m.get("ai"):
                st.caption("🧠 Written by JILFEMA AI on this computer from JILFEMA's help and your data summary — "
                           "check it before relying on it.")
                if m.get("rule_text"):
                    with st.expander("From JILFEMA's help (the source)"):
                        st.markdown(m["rule_text"])
            last = n == len(history) - 1
            if m.get("question"):
                st.code(m["question"], language=None, wrap_lines=True)
                st.caption("Copy with the icon at the top right and paste into a search engine or an online "
                           "assistant. Check it contains nothing confidential before you share it.")
            if last and m.get("setup"):
                plan = m["setup"]
                with st.container(border=True):
                    st.markdown(f"🪄 **I can set this up:** {plan['label']} — page **{plan['page']}**"
                                + (" *(chosen by JILFEMA AI, checked by JILFEMA)*" if plan.get("by_ai") else ""))
                    st.markdown("\n".join(f"- {line}" for line in plan["lines"]) or "- (the page opens with its "
                                                                                     "usual settings)")
                    if plan["problems"]:
                        st.caption("Not used: " + "; ".join(plan["problems"]))
                    st.button("✅ Apply and open the page", key=f"help_setup_{n}", type="primary",
                              on_click=_apply_setup, args=(plan,))
                    st.caption("Nothing is calculated until you look at the page; change any setting there.")
            if last and m.get("actions"):
                cols = st.columns(min(3, len(m["actions"])))
                for i, a in enumerate(m["actions"]):
                    cols[i % len(cols)].button(a["label"], key=f"help_act_{n}_{i}", on_click=_chat_action, args=(a,))
            if last and m.get("suggest"):
                st.caption("Suggestions:")
                cols = st.columns(2)
                for i, q in enumerate(m["suggest"]):
                    cols[i % 2].button(q, key=f"help_sug_{n}_{i}", on_click=_chat_send, args=(q, df),
                                       width="stretch")


def _download_model(label):
    from jilfema import activity, ai
    bar = st.progress(0.0, text=f"Downloading {label}…")
    try:
        ai.download(label, progress=lambda f: bar.progress(f, text=f"Downloading {label}… {int(100 * f)} %"))
        activity.log("AI model downloaded", label)
        st.session_state["_ai_msg"] = ("success", "Downloaded and verified. JILFEMA AI is ready.")
    except Exception as e:  # noqa: BLE001
        st.session_state["_ai_msg"] = ("error", f"Download failed: {e}")
    bar.empty()


def _install_engine():
    import subprocess
    from jilfema import ai, security
    try:
        out = subprocess.run(ai.install_command(), capture_output=True, text=True, timeout=1800)
        security.log("package-install", package="llama-cpp-python", ok=out.returncode == 0)
        if out.returncode == 0:
            st.session_state["_ai_msg"] = ("success", "AI engine installed. Close JILFEMA and start it again.")
        else:
            st.session_state["_ai_msg"] = ("error", ai.install_problem((out.stderr or "") + (out.stdout or "")))
    except Exception as e:  # noqa: BLE001
        st.session_state["_ai_msg"] = ("error", f"Installation failed: {e}")


def ai_settings():
    from jilfema import ai
    from jilfema.platform import IS_BROWSER
    S = st.session_state
    ready = _ai_ready()
    label = "🧠 JILFEMA AI (local model): " + ("on" if ready else "off — set up here")
    with st.expander(label, expanded=bool(S.get("_ai_msg"))):
        msg = S.pop("_ai_msg", None)
        if msg:
            getattr(st, msg[0])(msg[1])
        st.caption("A language model that runs **on this computer** and writes answers from JILFEMA's help and a "
                   "summary of your data (column names, types, ranges). Nothing is sent anywhere. It is downloaded "
                   "once (open licence, checksum verified). Without it, the offline assistant above still answers.")
        if IS_BROWSER:
            st.info("JILFEMA AI is not available in the **WebAssembly version** (start_windows_webassembly.bat, and "
                    "tablets): its model engine (llama.cpp) is a native program that cannot run inside the browser. "
                    "Use the normal version — **start_windows.bat** (or start_mac.command) or the desktop app — for "
                    "the AI. On Windows with Smart App Control on, the AI engine is blocked there too (it is not "
                    "signed), so Smart App Control must be off. The offline assistant above and the built-in "
                    "explanations (🧠 Explain) work in every version.")
            return
        if not ai.engine_available():
            st.warning("The AI engine (llama.cpp) is not installed. The desktop app includes it; when JILFEMA is "
                       "started with start_windows.bat / start_mac.command, install it once here (needs internet, "
                       "about 10–40 MB).")
            if st.button("Install the AI engine", key="ai_install"):
                with st.spinner("Installing the AI engine… (a few minutes)"):
                    _install_engine()
                st.rerun()
            return
        c1, c2 = st.columns([2, 1])
        label = c1.selectbox("Model", list(ai.MODELS), key="help_ai_model")
        m = ai.MODELS[label]
        c2.caption(f"Download {m['download_gb']} GB · needs ~{m['ram_gb']} GB memory · licence {m['licence']}")
        path = ai.local_path(label)
        if path:
            st.checkbox("Answer with JILFEMA AI", True, key="help_ai_on")
            c1, c2 = st.columns(2)
            c1.selectbox("Processor use while answering", list(ai.CPU_SHARES), key="help_ai_cpu",
                         help="Less processor = slower answers, but other programs stay responsive.")
            c2.selectbox("Free the memory after", [5, 10, 30, 0], index=1, key="help_ai_idle",
                         format_func=lambda m: f"{m} minutes without questions" if m else "never (fastest answers)",
                         help=f"The model uses about {m['ram_gb']} GB of memory while loaded.")
            st.caption("Model in memory now: " + ("yes" if ai.loaded() else "no (loaded at the next question)"))
            c1, c2 = st.columns(2)
            c1.button("Free the memory now", key="ai_unload", on_click=ai.unload, disabled=not ai.loaded())
            c2.button("🗑️ Delete this model", key="ai_delete", on_click=ai.delete, args=(label,))
        else:
            if st.button(f"⬇️ Download {label.split(' — ')[0].lower()} model ({m['download_gb']} GB, once)",
                         key="ai_download", help="From huggingface.co over HTTPS; size and SHA-256 checksum are "
                                                 "checked."):
                _download_model(label)
                st.rerun()


def faq_and_fixes():
    st.subheader("❔ Questions & what to try")
    fixes = [f for f in H.FAQ if f[0].startswith("What can I try")]
    other = [f for f in H.FAQ if not f[0].startswith("What can I try")]
    st.markdown("**🛠️ When something does not work**")
    for q, sec, a in fixes:
        with st.expander(q):
            st.markdown(a + f"\n\n*Section: {sec}*")
    st.markdown("**❔ Frequently asked questions**")
    for q, sec, a in other:
        with st.expander(q):
            st.markdown(a)


def demo_charts(topic, key="help"):
    """The demo charts of one help section, with a drop-down to pick one or show all."""
    from jilfema.help_demos import DEMOS
    demos = DEMOS.get(topic)
    if not demos:
        return
    st.subheader("📊 Demo charts")
    st.caption("Examples of the charts this section makes, drawn from the built-in example data. Load the same "
               "example data to make them yourself.")
    titles = [d[0] for d in demos]
    pick = st.selectbox("Demo chart", ["All demo charts"] + titles, key=f"{key}_demo_{topic}")
    for i, (title, where, example, fn) in enumerate(demos):
        if pick not in ("All demo charts", title):
            continue
        st.markdown(f"**{title}**  \nWhere: *{where}*" + (f" · Example data: *{example}*" if example else ""))
        try:
            out = fn()
        except Exception as e:  # noqa: BLE001 - a demo must never break the help page
            st.info(f"This demo could not be drawn here ({type(e).__name__}).")
            continue
        if out is None:
            st.info("This demo needs RDKit (structure drawing), which is not available here.")
        elif isinstance(out, str):
            st.html(f'<div style="overflow:auto;max-height:640px;border:1px solid #ddd;border-radius:6px">{out}</div>')
        else:
            show_fig(out, key=f"{key}_fig_{topic}_{i}")
        if example and st.button(f"Load the example data “{example}”", key=f"{key}_load_{topic}_{i}",
                                 on_click=_load_example, args=(example,)):
            st.success(f"Loaded “{example}”. Open *{where.split(' → ')[0]}* in the sidebar to try it.")


def _installation_check():
    """Only perform local I/O on explicit request. Do not retain local paths."""
    import shutil
    import tempfile
    from pathlib import Path
    from jilfema import __version__, project, report
    from jilfema.platform import IS_BROWSER

    with st.expander("Check this installation"):
        st.caption("Check versions, project storage and chart rendering on this device. No samples are uploaded.")
        if st.button("Run local checks", key="help_check_device"):
            checks = {"JILFEMA": __version__, **project.runtime_versions()}
            if IS_BROWSER:
                checks["Project storage"] = "Browser session. Download your project before closing."
            else:
                folder = st.session_state.get("project_directory")
                if folder:
                    try:
                        path = Path(folder)
                        path.mkdir(parents=True, exist_ok=True)
                        with tempfile.TemporaryFile(dir=path) as probe:
                            probe.write(b"JILFEMA")
                            probe.flush()
                        checks["Project storage"] = f"Writable · {shutil.disk_usage(path).free / 2**30:.1f} GiB free"
                    except OSError:
                        checks["Project storage"] = "Write check failed. Choose another project folder."
                else:
                    checks["Project storage"] = "No local folder selected"
            previous = st.session_state.pop("chart_engine", None)
            ok, _ = report.chart_engine_status()
            if previous and previous[0] != ok:
                for key in ("_img_cache", "_simplified_images", "_gallery_export_cache"):
                    st.session_state.pop(key, None)
            checks["Chart rendering"] = "Full image export available" if ok else "Use interactive HTML or supported simplified PNGs"
            st.session_state["_device_checks"] = (st.session_state.get("project_directory"), checks)
        saved = st.session_state.get("_device_checks")
        if saved and saved[0] == st.session_state.get("project_directory"):
            st.table([{"Component": k, "Result": v} for k, v in saved[1].items()])


def render(df=None):
    st.header("❓ Help — how to use JILFEMA")
    from jilfema import i18n
    _installation_check()
    mode = st.selectbox("What would you like to do?", MODES, key="help_mode", format_func=i18n.t)
    st.divider()
    if mode == MODES[4]:
        translations()
        return
    if mode == MODES[0]:
        chat(df)
        return
    if mode == MODES[2]:
        ask_box()
        return
    if mode == MODES[3]:
        faq_and_fixes()
        return
    st.subheader("📚 Browse the help")
    sections = list(H.TOPICS) + [WORKFLOWS, GUIDE]
    if st.session_state.get("help_section") not in sections:
        st.session_state["help_section"] = sections[0]
    topic = st.selectbox("Section", sections, key="help_section")
    if topic == GUIDE:
        guide_view()
    elif topic == WORKFLOWS:
        wf = st.selectbox("Task", list(H.WORKFLOWS), key="help_wf")
        for i, step in enumerate(H.WORKFLOWS[wf], 1):
            st.markdown(f"{i}. {step}")
        with st.expander("All workflows"):
            for name, steps in H.WORKFLOWS.items():
                st.markdown(f"**{name}**\n" + "\n".join(f"{i}. {s}" for i, s in enumerate(steps, 1)))
    else:
        st.markdown(H.TOPICS[topic])
        if topic in st.session_state.get("_page_names", []):
            st.button(f"➡️ Go to {topic}", key="help_go", on_click=_go_to_page, args=(topic,))
        demo_charts(topic)
    with st.expander("❔ Frequently asked questions"):
        for q, sec, a in H.FAQ:
            st.markdown(f"**{q}**  \n{a}")
    st.divider()
    md = H.full_markdown()
    docx_mime = "application/vnd.openxmlformats-officedocument.wordprocessingml.document"
    c1, c2, c3 = st.columns(3)
    c1.download_button("⬇️ User manual (Word)", H.to_docx(md), "JILFEMA_user_manual.docx", docx_mime,
                       key="help_docx")
    c2.download_button("⬇️ Validation guide (Word)", H.to_docx(H.guide_markdown()),
                       "JILFEMA_validation_guide.docx", docx_mime, key="help_guide_docx")
    c3.download_button("⬇️ Both as Markdown", md + "\n\n" + H.guide_markdown(), "JILFEMA_manual_and_guide.md",
                       "text/markdown", key="help_md")


def guide_view():
    st.caption("The validation guide: how to check JILFEMA's results and use them in publications and regulated "
               "work. The chat assistant and JILFEMA AI also answer from it. Download it as Word below.")
    secs = H.guide_sections()
    chapters = list(dict.fromkeys(c for c, _, _ in secs))
    ch = st.selectbox("Chapter", ["Whole guide"] + chapters, key="help_guide_ch")
    for c, h, t in secs:
        if ch in ("Whole guide", c):
            if h != c:
                st.markdown(f"#### {h}")
            elif ch == "Whole guide":
                st.markdown(f"### {c}")
            st.markdown(t)


def page_help(page):
    """Collapsed help panel at the top of a module page."""
    text = H.topic_for(page)
    if not text:
        return
    with st.expander("❓ How to use this page"):
        st.markdown(text)
        st.caption("Questions, demo charts and step-by-step workflows: open **❓ Help** in the sidebar.")


def translations():
    """🌐 Language files: coverage, collecting the texts on screen, templates for native speakers, loading files."""
    import json

    from jilfema import i18n
    from jilfema.platform import IS_BROWSER
    S = st.session_state
    st.subheader("🌐 Translations")
    st.markdown("Choose the language in the sidebar (**🌐 Language**). The menus, page names, buttons and page "
                "titles are translated; longer help texts and results stay in English until a translation is "
                "added, and the **AI assistant answers in the chosen language**. Hausa, Yorùbá and Igbo are first "
                "drafts to be checked by native speakers; **Abua** is an empty template for a native speaker.")
    code = st.selectbox("Language to work on", [c for c in i18n.LANGUAGES if c != "en"], format_func=i18n.label,
                        index=max(0, [c for c in i18n.LANGUAGES if c != "en"].index(S.get("ui_lang"))
                                  if S.get("ui_lang") in i18n.LANGUAGES and S.get("ui_lang") != "en" else 0),
                        key="tr_code")
    share, done, total = i18n.coverage(code)
    st.progress(share, text=f"{done} of {total} texts translated ({100 * share:.0f} %)"
                + (" — of the texts collected on screen" if i18n.seen() else " — of the menus, buttons and titles"))
    meta = i18n.template(code)["_meta"]
    st.caption(f"Status: {meta.get('status', '')}")
    st.markdown("**1. Collect the texts you need** — tick the box, then open the pages you use: every English text "
                "shown is recorded (only on this computer, never your data).")
    S["i18n_collect"] = st.checkbox("Collect the texts on screen", S.get("i18n_collect", False), key="tr_collect")
    c1, c2 = st.columns(2)
    c1.caption(f"{len(i18n.seen())} different texts collected so far.")
    if c2.button("Forget the collected texts", key="tr_clear"):
        i18n.clear_seen()
        st.rerun()
    st.markdown("**2. Download the file**, translate the empty values (a text editor or any JSON editor; keep the "
                "emojis and the **bold** marks), and **3. load it back**.")
    tmpl = i18n.template(code)
    st.download_button(f"⬇️ Translation file for {i18n.LANGUAGES[code][0]} ({len(tmpl['strings'])} texts)",
                       json.dumps(tmpl, ensure_ascii=False, indent=1).encode("utf-8"), f"jilfema_{code}.json",
                       "application/json", key="tr_dl")
    up = st.file_uploader("Load a translated file (.json)", type=["json"], key="tr_up")
    if up is not None and st.button("Use this translation", key="tr_use"):
        try:
            data = json.loads(up.getvalue().decode("utf-8"))
            path = i18n.save_user_file(code, data)
            n = sum(1 for v in data["strings"].values() if v.strip())
            st.success(f"{n} translated texts loaded" + ("" if IS_BROWSER else f" and kept in {path}") + ".")
        except (ValueError, UnicodeDecodeError) as e:
            st.error(f"Could not use this file: {e}")
    with st.expander("How translations work"):
        st.markdown("- Only texts on screen are translated: settings, column names, numbers, units and results "
                    "are never changed, so analyses give the same results in every language.\n"
                    "- A text without a translation is shown in English.\n"
                    "- Your own file is kept in `~/.jilfema/locales/` and wins over the built-in one, text by "
                    "text; send it to the developer to include it for everyone.\n"
                    "- Some choices in lists stay in English, because the analyses use them.")
