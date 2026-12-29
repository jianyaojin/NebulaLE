"""
This is just a hook script that grabs the latest release version, assuming that releases are formatted in reverse order.

In other words:

Releases:
- v3      <---- Latest
- v2
- v1

... and allows the index.md on the main page to automatically grab that. When v4 is released it becomes v4 and so on.

"""


import re
from mkdocs.exceptions import PluginError


def on_page_markdown(markdown, *, page, files, **kwargs):

    if page.file.src_uri != "index.md":
        return markdown

    for name, folder in [
        ("Nebula", "nebula"),
        ("cstool", "cstool")
    ]:

        marker = "{{latest-" + name + "}}"

        if marker not in markdown:
            continue

        pattern = rf"release-notes/{folder}/v(\d+)\.(\d+)\.(\d+)\.md"

        releases = {}

        for file in files.documentation_pages():
            match = re.fullmatch(pattern, file.src_uri)

            if match:
                releases[tuple(map(int, match.groups()))] = file.src_uri

        if not releases:
            raise PluginError(
                f"No vX.Y.Z.md files in docs/release-notes/{folder}/"
            )

        latest = max(releases)
        version = ".".join(map(str, latest))

        link = f"[{name} v{version}]({releases[latest]})"

        markdown = markdown.replace(marker, link)

    return markdown