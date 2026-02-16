# Build the documentation site (MkDocs)

This folder contains a ready-to-build MkDocs site for the `gca` package.

## 1) Install dependencies

From your `gca_refactored` repo root (or any environment where `gca` is importable):

```bash
pip install -U mkdocs mkdocs-material mkdocstrings[python] pymdown-extensions
pip install -e .
```

## 2) Serve locally

From *this* folder (the one that contains `mkdocs.yml`):

```bash
mkdocs serve
```

## 3) Build a static site

```bash
mkdocs build
```

This generates a `site/` folder with static HTML.
