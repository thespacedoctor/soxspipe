# Changelog entries

This folder holds the unreleased changelog entries, one file per ticket, for anyone who opens a pull request. Separate files stop two open pull requests from editing the same lines of `CHANGES.md`.

## Add an entry

1. Create `changes/DY-<n>.md`, named after your ticket. Without a ticket, use a short name, such as `changes/fix-typos.md`.
2. Write each entry on one line, in the form `* **TYPE**: description (DY-<n>).` `TYPE` is `FEATURE`, `ENHANCEMENT`, `REFACTOR`, `DOCS`, `FIXED`, or `TEST`.
3. Check the files from the repository root:

   ```bash
   python tools/check_changelog.py CHANGES.md
   ```

Do not add entries to `CHANGES.md` itself. Entries already in its unreleased block stay there.

## At release

On the release branch, run this command from the repository root:

```bash
python tools/build_changelog.py
```

It moves every entry into the unreleased block of `CHANGES.md`, sorts the block by type, and deletes the entry files. The release workflow stops if an entry file is left.
