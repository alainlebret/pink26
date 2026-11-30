#!/bin/sh
# Copyright pink26 contributors (2026)
#
# This software is an image processing library whose purpose is to be
# used primarily for research and teaching.
#
# This software is governed by the CeCILL  license under French law and
# abiding by the rules of distribution of free software. You can  use,
# modify and/ or redistribute the software under the terms of the CeCILL
# license as circulated by CEA, CNRS and INRIA at the following URL
# "http://www.cecill.info".
#
# As a counterpart to the access to the source code and  rights to copy,
# modify and redistribute granted by the license, users are provided only
# with a limited warranty  and the software's author,  the holder of the
# economic rights,  and the successive licensors  have only  limited
# liability.
#
# In this respect, the user's attention is drawn to the risks associated
# with loading,  using,  modifying and/or developing or reproducing the
# software by the user in light of its specific status of free software,
# that may mean  that it is complicated to manipulate,  and  that  also
# therefore means  that it is reserved for developers  and  experienced
# professionals having in-depth computer knowledge. Users are therefore
# encouraged to load and test the software's suitability as regards their
# requirements in conditions enabling the security of their systems and/or
# data to be ensured and,  more generally, to use and operate it in the
# same conditions as regards security.
#
# The fact that you are presently reading this means that you have had
# knowledge of the CeCILL license. You don't have to accept the License,
# but note that nothing other than this License grants you permission
# to use, propagate or modify any covered work.
#

# Copies reference Pink files, as committed at PINK_COMMIT, into
# tests/oracle/pink_ref/ (relative paths kept) and records
# "<path> <sha256>" in VENDORED.txt.
# The repository holds UTF-8 only: a file that is not valid UTF-8 (some Pink
# sources are ISO-8859-1) is converted from ISO-8859-1, and the recorded
# sha256 is that of the converted copy. A file that mixes both encodings
# stops the script.
# Pink's src/lib/lskeletons.c and src/lib/mcrbt.c contain U+FFFD where an
# old conversion lost accented letters. Their copies in pink_ref have those
# letters restored by hand (only comments and one debug string change), so
# their VENDORED.txt hashes cannot be rebuilt from PINK_COMMIT. The script
# never overwrites such a copy: it keeps it and prints a note.
# All files are fetched and checked first; pink_ref and VENDORED.txt change
# only when every file passes.
# Usage: tests/oracle/vendor.sh <PINK_SRC> <relative file>...
# PINK_SRC is a git clone of Pink that contains PINK_COMMIT; its checked-out
# branch and working tree are not used.
set -eu

PINK_COMMIT=ec220f1ee8887220d7b8fb36c79cb2720843f9c3

if [ "$#" -lt 2 ]; then
    echo "usage: $0 <PINK_SRC> <relative file>..." >&2
    exit 2
fi
src=$1
shift

if ! git -C "$src" cat-file -e "$PINK_COMMIT^{commit}" 2>/dev/null; then
    echo "error: commit $PINK_COMMIT not found in $src" >&2
    exit 1
fi

dest=$(cd "$(dirname "$0")" && pwd)/pink_ref
list=$dest/VENDORED.txt
mkdir -p "$dest"
touch "$list"

if command -v sha256sum >/dev/null 2>&1; then
    sha() { sha256sum "$1" | cut -d' ' -f1; }
else
    sha() { shasum -a 256 "$1" | cut -d' ' -f1; }
fi

# Byte patterns (basic regular expressions, matched with LC_ALL=C).
p_fffd=$(printf '\357\277\275')
# UTF-8 text read as ISO-8859-1: "Ã" or "Â" followed by a U+0080-U+00BF
# character, or "â" followed by a C1 control (a '’', '—' or '…').
p_a=$(printf '\303[\202\203]\302[\200-\277]')
p_b=$(printf '\303\242\302[\200-\237]')

# Pass 1: fetch, convert and check every file into "$f.tmp"; on any error,
# remove the temporary files and leave pink_ref untouched.
tmps=""
cleanup() { for t in $tmps; do rm -f "$t" "$t.utf8"; done; }
fail() { cleanup; echo "error: $*" >&2; exit 1; }
keep=""
for f in "$@"; do
    mkdir -p "$dest/$(dirname "$f")"
    tmps="$tmps $dest/$f.tmp"
    # Read the file from the pinned commit, not from the working tree, so
    # that local edits in PINK_SRC cannot leak into the reference.
    git -C "$src" show "$PINK_COMMIT:$f" > "$dest/$f.tmp" ||
        fail "cannot read $f at commit $PINK_COMMIT"
    if ! iconv -f UTF-8 -t UTF-8 "$dest/$f.tmp" > /dev/null 2>&1; then
        # Every byte sequence is valid ISO-8859-1: this conversion cannot
        # fail on the content itself.
        iconv -f ISO-8859-1 -t UTF-8 "$dest/$f.tmp" > "$dest/$f.tmp.utf8" ||
            fail "cannot convert $f to UTF-8"
        if LC_ALL=C grep -q -e "$p_a" -e "$p_b" "$dest/$f.tmp.utf8"; then
            fail "$f mixes UTF-8 and ISO-8859-1, convert it by hand"
        fi
        mv "$dest/$f.tmp.utf8" "$dest/$f.tmp"
        echo "note: $f converted from ISO-8859-1 to UTF-8" >&2
    fi
    if LC_ALL=C grep -q -e "$p_fffd" "$dest/$f.tmp"; then
        [ -f "$dest/$f" ] && ! LC_ALL=C grep -q -e "$p_fffd" "$dest/$f" ||
            fail "$f contains U+FFFD (letters lost upstream): restore them" \
                 "by hand in a copy at $dest/$f, see src/legacy/$(basename "$f")"
        rm -f "$dest/$f.tmp"
        keep="$keep $f"
        echo "note: $f contains U+FFFD upstream, kept the restored copy" >&2
        continue
    fi
    # Keep the executable bit recorded in the commit (Pink's sources are
    # committed as 100755), as cp did from the working tree.
    mode=$(git -C "$src" ls-tree "$PINK_COMMIT" -- "$f" | cut -d' ' -f1)
    if [ "$mode" = 100755 ]; then
        chmod +x "$dest/$f.tmp"
    fi
done

# Pass 2: install the checked files and record their hashes.
for f in "$@"; do
    case " $keep " in *" $f "*) continue ;; esac
    mv "$dest/$f.tmp" "$dest/$f"
    # Drop the previous line of $f, if any, comparing the first field as a
    # plain string (ENVIRON, unlike awk -v, keeps backslashes and the path
    # is not used as a regular expression). awk fails only on real errors.
    file="$f" awk '$1 != ENVIRON["file"]' "$list" > "$list.tmp"
    echo "$f $(sha "$dest/$f")" >> "$list.tmp"
    mv "$list.tmp" "$list"
done

# New vendored files may define new symbols: refresh the prefix header.
"$(dirname "$0")/make_prefix_header.sh"
