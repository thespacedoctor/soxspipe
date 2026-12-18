#!/usr/bin/env python
"""*join the per-ticket changelog files into the unreleased block of `CHANGES.md`*

Each pull request adds its own file, `changes/<ticket>.md`, so two open pull requests never
edit the same lines of `CHANGES.md`. At release this script moves every bullet into the
unreleased block (the lines before the first `## ` heading), sorts the block by type and
deletes the files. Bullets of the same type keep their order, with the joined ones last.

**Usage**, from the repository root:

```bash
python tools/build_changelog.py
```

Exit status is 0 on success, 1 when a file or the unreleased block is malformed (nothing is
then changed), and 2 when a file could not be read or written.
"""

from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

CHANGELOG = Path("CHANGES.md")
FRAGMENT_FOLDER = "changes"
FRAGMENT_README = "README.md"

# THE ORDER IN WHICH A RELEASE BLOCK LISTS ITS TYPES
CHANGE_TYPES = ("FEATURE", "ENHANCEMENT", "REFACTOR", "DOCS", "FIXED", "TEST")
BULLET_PATTERN = re.compile(rf"^\* \*\*({'|'.join(CHANGE_TYPES)})(?:\*\*:|:\*\*) \S")


def fragment_paths(root: Path) -> list[Path]:
    """*list the per-ticket changelog files in name order*

    **Key Arguments:**

    - ``root`` -- the folder that holds `CHANGES.md`

    **Return:**

    - ``paths`` -- every `changes/*.md` except the README
    """
    return sorted(path for path in (root / FRAGMENT_FOLDER).glob("*.md") if path.name != FRAGMENT_README)


def malformed_lines(text: str) -> list[tuple[int, str]]:
    """*find the lines that are neither blank nor a one-line typed bullet*

    **Key Arguments:**

    - ``text`` -- the text of one per-ticket file, or of the unreleased block

    **Return:**

    - ``lines`` -- the line number and text of each malformed line
    """
    return [
        (number, line)
        for number, line in enumerate(text.splitlines(), start=1)
        if line.strip() and not BULLET_PATTERN.match(line)
    ]


def fragment_problems(path: Path, text: str) -> list[str]:
    """*describe what is wrong with one per-ticket file*

    **Key Arguments:**

    - ``path`` -- the path of the file, used in the messages
    - ``text`` -- the text of the file

    **Return:**

    - ``problems`` -- one message per problem, empty for a good file
    """
    if not text.strip():
        return [f"{path}: the file is empty"]
    expected = f"expected '* **TYPE**: description' on one line, TYPE one of {', '.join(CHANGE_TYPES)}"
    return [f"{path}: line {number}: {expected}: {line}" for number, line in malformed_lines(text)]


def join_bullets(changelog: str, bullets: list[str]) -> str:
    """*add bullets to the unreleased block and sort the block by type*

    **Key Arguments:**

    - ``changelog`` -- the text of `CHANGES.md`, whose first line is the title
    - ``bullets`` -- the bullets to add

    **Return:**

    - ``joined`` -- the new text of `CHANGES.md`
    """
    title, _, rest = changelog.partition("\n")
    unreleased, heading, released = _split_unreleased(rest)
    block = [line for line in unreleased.splitlines() if line.strip()] + bullets
    ordered = sorted(block, key=_type_rank)

    return f"{title}\n\n" + "\n".join(ordered) + "\n" + (f"\n{heading}{released}" if heading else "")


def _split_unreleased(rest: str) -> tuple[str, str, str]:
    """*split the text after the title at the first release heading*"""
    match = re.search(r"^## ", rest, flags=re.MULTILINE)
    if match is None:
        return rest, "", ""
    return rest[: match.start()], match.group(), rest[match.end() :]


def _type_rank(bullet: str) -> int:
    """*return the position of a bullet's type in `CHANGE_TYPES`*"""
    match = BULLET_PATTERN.match(bullet)
    if match is None:
        raise ValueError(f"not a typed changelog bullet: {bullet}")
    return CHANGE_TYPES.index(match.group(1))


def main(argv: list[str] | None = None) -> int:
    """*join the per-ticket files from the command line*

    **Key Arguments:**

    - ``argv`` -- the command-line arguments, excluding the program name. Default *None*, i.e. `sys.argv[1:]`

    **Return:**

    - ``status`` -- 0 on success, 1 when something is malformed, 2 when a file could not be read or written
    """
    argparse.ArgumentParser(description="Join changes/*.md into CHANGES.md and delete them.").parse_args(argv)

    paths = fragment_paths(CHANGELOG.parent)
    try:
        changelog = CHANGELOG.read_text(encoding="utf-8-sig")
        texts = {path: path.read_text(encoding="utf-8-sig") for path in paths}
    except (OSError, UnicodeError) as error:
        print(f"could not read the changelog: {error}", file=sys.stderr)
        return 2
    if not paths:
        print(f"no files to join in {FRAGMENT_FOLDER}/")
        return 0

    problems = [problem for path, text in texts.items() for problem in fragment_problems(path, text)]
    unreleased = _split_unreleased(changelog.partition("\n")[2])[0]
    problems += [
        f"{CHANGELOG}: the unreleased block holds a line it cannot sort: {line}"
        for _, line in malformed_lines(unreleased)
    ]
    if problems:
        print("\n".join(problems))
        return 1

    bullets = [line.rstrip() for text in texts.values() for line in text.splitlines() if line.strip()]
    try:
        CHANGELOG.write_text(join_bullets(changelog, bullets), encoding="utf-8")
        for path in paths:
            path.unlink()
    except OSError as error:
        print(
            f"could not finish the join; restore the files with git before you run it again: {error}", file=sys.stderr
        )
        return 2
    print(f"joined {len(bullets)} bullets from {len(paths)} files into {CHANGELOG}")

    return 0


if __name__ == "__main__":
    sys.exit(main())
