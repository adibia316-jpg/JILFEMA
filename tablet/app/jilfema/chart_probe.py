"""Small, isolated desktop check for the optional static chart renderer."""

import os
import subprocess
import sys


def _render_test():
    from plotly.graph_objects import Figure, Scatter

    image = Figure(Scatter(x=[0, 1], y=[0, 1])).to_image(format="png", width=100, height=100)
    if not image.startswith(b"\x89PNG\r\n\x1a\n"):
        raise ValueError("The chart renderer did not return a PNG.")


def check(browser):
    """Keep browser initialization failures and stalled background workers out of the app."""
    if getattr(sys, "frozen", False) or not sys.executable:
        _render_test()
        return
    env = os.environ.copy()
    if browser:
        env["BROWSER_PATH"] = browser
    try:
        probe = subprocess.run(
            [sys.executable, "-m", "jilfema.chart_probe"],
            cwd=os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
            env=env,
            capture_output=True,
            timeout=30,
            text=True,
            errors="replace",
            creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0),
        )
    except subprocess.TimeoutExpired as exc:
        raise RuntimeError("The chart renderer did not respond within 30 seconds.") from exc
    if probe.returncode:
        reason = probe.stdout.strip() or "The chart renderer could not start."
        raise RuntimeError(reason)


if __name__ == "__main__":
    try:
        _render_test()
    except Exception as exc:
        print((str(exc).strip() or type(exc).__name__).splitlines()[0][:200], flush=True)
        # Failed Kaleido launches can leave non-daemon workers waiting forever.
        # Only this disposable child runs here. It has no project data or open reports.
        os._exit(1)
