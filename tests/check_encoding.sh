#!/bin/sh
# Fail when a file of the repository is not clean UTF-8 text, that is when it:
#   - is not valid UTF-8 (for instance ISO-8859-1),
#   - contains a byte order mark (U+FEFF),
#   - contains a U+FFFD replacement character (a character lost by an
#     earlier conversion),
#   - contains typical mojibake (UTF-8 text decoded as Latin-1, then
#     encoded again).
# Every file that git tracks or would track (git ls-files) is scanned,
# tests/oracle/pink_ref included, except the files that .gitattributes marks
# "binary". Outside a git work tree (for instance an exported tarball) the
# check cannot tell sources from local files: it prints a warning and passes.
# Usage: tests/check_encoding.sh [root]   (default: the repository root)
# Portable sh: macOS grep has no -P, so the byte patterns are built with printf.

root=${1:-$(dirname "$0")/..}
cd "$root" || exit 2

if ! git rev-parse --is-inside-work-tree >/dev/null 2>&1; then
    echo "check_encoding: skipped, $(pwd) is not a git work tree" >&2
    exit 0
fi

# Basic regular expressions, matched byte-wise (LC_ALL=C).
# U+FEFF (byte order mark).
p_bom=$(printf '\357\273\277')
# U+FFFD itself; U+FFFD encoded twice.
p_fffd=$(printf '\357\277\275')
p_fffd2=$(printf '\303\257\302\277\302\275')
# "Ã" or "Â" followed by a U+0080-U+00BF character.
p_a=$(printf '\303[\202\203]\302[\200-\277]')
# "â" followed by two C1 controls or Latin-1 symbols: an en dash decoded as Latin-1.
p_b=$(printf '\303\242\302[\200-\237]')

# core.quotePath=false: paths with non-ASCII characters are printed as they
# are, not quoted with octal escapes. Paths are split on newlines only (no
# repository path contains one), and set -f keeps *, ? and [ literal.
list=$(git -c core.quotePath=false ls-files -co --exclude-standard)
set -f
IFS='
'
status=0
for f in $list; do
    [ -f "$f" ] || continue # tracked but deleted in the work tree
    case $(git check-attr binary -- "$f") in
        *": binary: set") continue ;;
    esac
    if ! iconv -f UTF-8 -t UTF-8 "$f" >/dev/null 2>&1; then
        echo "$f: not valid UTF-8 (convert it, for instance with iconv -f ISO-8859-1 -t UTF-8)"
        status=1
        continue
    fi
    if LC_ALL=C grep -q -e "$p_bom" "$f"; then
        echo "$f: byte order mark (U+FEFF)"
        status=1
        continue
    fi
    for p in "$p_fffd" "$p_fffd2" "$p_a" "$p_b"; do
        if LC_ALL=C grep -q -e "$p" "$f"; then
            echo "$f: replacement character or mojibake:"
            LC_ALL=C grep -n -e "$p" "$f" | head -3 | cut -c1-120
            status=1
            break
        fi
    done
done

[ "$status" -eq 0 ] && echo "check_encoding: ok"
exit "$status"
