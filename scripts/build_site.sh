#!/usr/bin/env bash
# Build the project website (mdBook, book/) into target/book, with the web
# app from target/web under app/, and check its internal links.
# MDBOOK=/path/to/mdbook overrides the binary on PATH.
# Preview with live reload: mdbook serve book
set -euo pipefail
cd "$(dirname "$0")/.."

mdbook="${MDBOOK:-mdbook}"
out=target/book

"$mdbook" build book
# Files the pages link to that are not Markdown chapters.
cp CITATION.cff LICENSE "$out/"
# The web app (scripts/build_web.sh), under app/.
if [[ -f target/web/index.html ]]; then
  cp -r target/web "$out/app"
else
  echo "note: target/web not built (scripts/build_web.sh); the site has no app/" >&2
fi
python3 scripts/check_site_links.py "$out" /cpgisle/
echo "site: $out/index.html"
