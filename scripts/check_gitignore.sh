#!/bin/bash
# Fail if any gitignored files are tracked

IGNORED_TRACKED=$(git ls-files -i --exclude-standard 2>/dev/null)

if [ -n "$IGNORED_TRACKED" ]; then
    echo "ERROR: The following gitignored files are tracked:"
    echo "$IGNORED_TRACKED"
    echo ""
    echo "Run: git rm --cached <file> to untrack them"
    exit 1
fi

echo "OK: No gitignored files are tracked"
exit 0
