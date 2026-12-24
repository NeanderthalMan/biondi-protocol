#!/bin/sh
# Rebuild docs/biondi-protocol-explained.pdf. Run from the repo root.
set -e
PYTHONPATH=. "${PYTHON:-.venv/bin/python}" docs/explainer/figures.py
"/Applications/Google Chrome.app/Contents/MacOS/Google Chrome" --headless --disable-gpu \
  --no-pdf-header-footer --print-to-pdf="$PWD/docs/biondi-protocol-explained.pdf" \
  "file://$PWD/docs/explainer/explainer.html"
