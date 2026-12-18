"""`mtea-web`: start the local visualizer."""
from __future__ import annotations

import argparse
import sys


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(prog="mtea-web", description="Start the local MTEApy task visualizer.")
    parser.add_argument("--host", default="127.0.0.1", help="interface to listen on (default: 127.0.0.1, local only)")
    parser.add_argument("--port", type=int, default=8765, help="port (default: 8765)")
    args = parser.parse_args(argv)
    try:
        import uvicorn
        import fastapi            # noqa: F401
        import multipart          # noqa: F401  (python-multipart: file uploads)
    except ImportError as error:
        sys.exit(f"The visualizer needs extra dependencies ({error}). Install them with:\n"
                 '    pip install "mteapy[webapp]"')
    print(f"Open http://{'127.0.0.1' if args.host in ('0.0.0.0', '::') else args.host}:{args.port}/")
    uvicorn.run("mteapy.webapp.server:app", host=args.host, port=args.port)


if __name__ == "__main__":
    main()
