"""SSH-only account provisioning/reset; passwords never appear in argv."""

import argparse
import getpass
import sys

from .config import Config
from .store import Store


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("username")
    parser.add_argument("--password-stdin", action="store_true")
    args = parser.parse_args()
    password = sys.stdin.readline().rstrip("\r\n") if args.password_stdin else getpass.getpass("Administrator password: ")
    if not args.password_stdin and password != getpass.getpass("Confirm password: "):
        raise SystemExit("Passwords do not match")
    store = Store(Config.from_env().state_dir / "admin.sqlite")
    store.set_admin(args.username, password)
    print("Administrator saved; existing sessions revoked.")


if __name__ == "__main__":
    main()
