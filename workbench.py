# Copyright (c) 2026 Adibia .U. Nathan. All rights reserved.
"""Run the optional free local validation interface without Streamlit."""

import argparse
import webbrowser

from jilfema.workbench import make_server


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--no-browser", action="store_true")
    parser.add_argument("--port", type=int, default=0)
    args = parser.parse_args()
    server, url = make_server(args.port)
    print("JILFEMA local validation workbench (keep this window open).", flush=True)
    print(url, flush=True)
    if not args.no_browser:
        webbrowser.open(url)
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        pass
    finally:
        server.server_close()


if __name__ == "__main__":
    main()
