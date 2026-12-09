#!/usr/bin/env python3
"""Check the internal links of the built website (scripts/build_site.sh).

Every relative href/src in the HTML must point to a file of the site, and a
#fragment must be an id in the target page. External links are not checked.
Usage: check_site_links.py SITE_DIR [SITE_URL_PREFIX]
"""

import sys
from html.parser import HTMLParser
from pathlib import Path
from urllib.parse import unquote, urlsplit


class Page(HTMLParser):
    def __init__(self):
        super().__init__()
        self.links = []
        self.ids = set()

    def handle_starttag(self, tag, attrs):
        for name, value in attrs:
            if name == "id" and value:
                self.ids.add(value)
            elif name in ("href", "src") and value is not None:
                self.links.append(value)


def parse(path, cache={}):
    if path not in cache:
        page = Page()
        page.feed(path.read_text(encoding="utf-8"))
        cache[path] = page
    return cache[path]


def main():
    site = Path(sys.argv[1]).resolve()
    prefix = sys.argv[2] if len(sys.argv) > 2 else "/"
    errors = 0
    pages = sorted(site.rglob("*.html"))
    for page_path in pages:
        for link in parse(page_path).links:
            url = urlsplit(link)
            if url.scheme or url.netloc or link.startswith("{{"):
                continue  # external, or a template left for JavaScript
            if url.path.startswith("/"):
                if not url.path.startswith(prefix):
                    continue
                target = site / unquote(url.path[len(prefix) :])
            elif url.path:
                target = page_path.parent / unquote(url.path)
            else:
                target = page_path
            target = target.resolve()
            if target.is_dir():
                target = target / "index.html"
            rel = page_path.relative_to(site)
            if not target.is_file():
                print(f"{rel}: broken link {link}")
                errors += 1
            elif url.fragment and target.suffix == ".html":
                if unquote(url.fragment) not in parse(target).ids:
                    print(f"{rel}: missing anchor {link}")
                    errors += 1
    print(f"{len(pages)} pages, {errors} broken links")
    return 1 if errors else 0


if __name__ == "__main__":
    sys.exit(main())
