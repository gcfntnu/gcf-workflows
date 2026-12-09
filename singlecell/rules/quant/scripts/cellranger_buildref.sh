#!/usr/bin/env bash
# Project image overrides may still use the pre-v11 reference commands.
set -euo pipefail
subcommand=$1
shift
if cellranger buildref --help >/dev/null 2>&1; then
    exec cellranger buildref "$subcommand" "$@"
fi
case "$subcommand" in
    gex) exec cellranger mkref "$@" ;;
    gtf) exec cellranger mkgtf "$@" ;;
    *) exit 2 ;;
esac
