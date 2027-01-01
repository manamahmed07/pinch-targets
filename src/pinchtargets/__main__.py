"""Allow ``python -m pinchtargets streams.csv --dtmin 10``."""

from .cli import main

if __name__ == "__main__":
    raise SystemExit(main())
