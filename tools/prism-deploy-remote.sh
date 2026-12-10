#!/bin/bash
#
# Server half of tools/prism-deploy. Not run by hand: the Mac sends this file
# over ssh (`ssh <server> bash -s -- <command> <base> ...`), so the servers
# never need their own copy and always run the version that matches the Mac.
#
# Layout under <base> (/home/users/jklee on nkstar, /UKSTAR_HOME/jklee on ukstar):
#   PRISM_dev/                 staged commit, tested by hand (vendor -> prism_vendor)
#   PRISM_dev.prev/            previous stage (one kept)
#   prism_vendor/              shared bundled Python (cpython-3.8), one per server
#   prism_releases/<tag>/      promoted releases (vendor -> prism_vendor)
#   prism_releases/HISTORY     "<date> <tag> <commit>" per production switch
#   PRISM -> prism_releases/<tag>
#       /usr/local/bin/prism (root) -> <base>/PRISM/run_prism.sh, so the
#       production path never changes; only the PRISM symlink is swapped.
#
set -euo pipefail
umask 022

HOST=$(hostname -s)
say() { echo "  [$HOST] $*"; }
die() { echo "  [$HOST] ERROR: $*" >&2; exit 1; }

STAMP=.prism_deploy        # key=value file written into every staged/released tree

stamp_get() {  # <dir> <key>
    [ -f "$1/$STAMP" ] && sed -n "s/^$2=//p" "$1/$STAMP" | head -1 || true
}

# Launcher sanity: the checks that keep `prism` from breaking for every user
# (no CRLF, executable, parses, resolves its own home, bundled Python runs).
# This is not a functional test of PRISM; that is done by hand on PRISM_dev.
check_tree() {  # <dir> <expected VERSION>
    local d=$1 want=$2 l=$1/run_prism.sh got
    [ -f "$l" ] || die "run_prism.sh missing in $d"
    [ -x "$l" ] || die "run_prism.sh is not executable in $d"
    if grep -q $'\r' "$l"; then die "run_prism.sh has CRLF line endings"; fi
    bash -n "$l" || die "run_prism.sh has a syntax error"
    got=$("$l" --help 2>&1 | sed -n 's/^PRISM v\([^ ]*\) .*/\1/p' | head -1)
    [ "$got" = "$want" ] || die "run_prism.sh --help reports '${got:-nothing}', expected $want"
    "$l" python -c 'import sys' || die "bundled Python does not start from $d"
    if find "$d" -path "$d/vendor" -prune -o ! -perm -o=r -print | grep -q .; then
        die "files not readable by other users in $d"
    fi
}

fix_perms() {  # <dir>: readable by all, writable only by owner, *.sh executable
    chmod -R u+rwX,go+rX,go-w "$1"
    find "$1" -name '*.sh' -type f -exec chmod 755 {} +
}

ensure_vendor() {  # <base>: create the shared vendor once
    local b=$1
    [ -x "$b/prism_vendor/cpython-3.8/bin/python3.8" ] && return 0
    [ -e "$b/prism_vendor" ] && die "$b/prism_vendor exists but has no cpython-3.8"
    if [ -d "$b/PRISM_dev/vendor" ] && [ ! -L "$b/PRISM_dev/vendor" ]; then
        say "moving PRISM_dev/vendor -> prism_vendor (one-time)"
        mv "$b/PRISM_dev/vendor" "$b/prism_vendor"
        ln -s "$b/prism_vendor" "$b/PRISM_dev/vendor"   # old dev tree keeps working
    elif [ -d "$b/PRISM/vendor" ]; then
        say "copying PRISM/vendor -> prism_vendor (one-time, ~1.3 GB)"
        cp -a "$(readlink -f "$b/PRISM/vendor")" "$b/prism_vendor.tmp"
        mv "$b/prism_vendor.tmp" "$b/prism_vendor"
    else
        die "no vendor to create prism_vendor from"
    fi
}

running_from() {  # <dir>: PIDs of processes started from that tree
    pgrep -f "^[^ ]*$1/" 2>/dev/null || true
}

cmd=${1:-}; shift || true
case "$cmd" in

stage)  # <base> <incoming dir> <commit> <describe> <version> <who>
    b=$1 inc=$2 commit=$3 desc=$4 ver=$5 who=$6
    [ -d "$inc" ] || die "incoming tree $inc not found"
    ensure_vendor "$b"
    fix_perms "$inc"
    ln -sfn "$b/prism_vendor" "$inc/vendor"
    printf 'commit=%s\ndescribe=%s\nversion=%s\nstaged_at=%s\nstaged_by=%s\n' \
        "$commit" "$desc" "$ver" "$(date '+%F %T')" "$who" > "$inc/$STAMP"
    chmod 644 "$inc/$STAMP"
    check_tree "$inc" "$ver"
    pids=$(running_from "$b/PRISM_dev")
    [ -n "$pids" ] && say "note: PRISM_dev is in use (pid $(echo $pids)); those sessions keep the old files"
    if [ -d "$b/PRISM_dev" ]; then
        if [ -f "$b/PRISM_dev/$STAMP" ]; then
            rm -rf "$b/PRISM_dev.prev"
            mv "$b/PRISM_dev" "$b/PRISM_dev.prev"
        else
            bk="$b/PRISM_dev.before-prism-deploy"
            [ -e "$bk" ] && die "$bk already exists; remove it or move it away first"
            say "keeping the old hand-made PRISM_dev as $(basename "$bk")"
            mv "$b/PRISM_dev" "$bk"
        fi
    fi
    mv "$inc" "$b/PRISM_dev"
    say "PRISM_dev = $desc ($ver)  ->  $b/PRISM_dev/run_prism.sh"
    ;;

devcommit)  # <base>
    stamp_get "$1/PRISM_dev" commit
    ;;

prodcommit)  # <base>
    [ -L "$1/PRISM" ] && stamp_get "$1/PRISM" commit || true
    ;;

status)  # <base>
    b=$1
    d=$b/PRISM_dev
    if [ -f "$d/$STAMP" ]; then
        echo "  dev : $(stamp_get "$d" describe)  $(stamp_get "$d" commit | cut -c1-7)  v$(stamp_get "$d" version)  staged $(stamp_get "$d" staged_at)"
    elif [ -d "$d" ]; then
        echo "  dev : hand-made (not staged by prism-deploy)"
    else
        echo "  dev : none"
    fi
    if [ -L "$b/PRISM" ]; then
        t=$(readlink "$b/PRISM")
        c=$(stamp_get "$b/PRISM" commit)
        echo "  prod: $(basename "$t")  ${c:0:7}  v$(stamp_get "$b/PRISM" version)"
    elif [ -d "$b/PRISM" ]; then
        v=$(sed -n 's/^VERSION *= *"\(.*\)".*/\1/p' "$b/PRISM/config/app_config.py" 2>/dev/null)
        echo "  prod: plain directory v$v (not migrated yet)"
    else
        echo "  prod: none"
    fi
    if [ -d "$b/prism_releases" ]; then
        echo "  releases: $(cd "$b/prism_releases" && ls -d */ 2>/dev/null | tr -d / | tr '\n' ' ')"
    fi
    n=$(ps -eo args | grep -c '[p]ython3.8 main.py' || true)
    echo "  PRISM GUI sessions on $HOST: $n"
    ;;

prepare)  # <base> <tag> <commit>: copy the tested PRISM_dev into prism_releases/<tag>
    b=$1 tag=$2 commit=$3
    [ -L "$b/PRISM" ] || die "$b/PRISM is still a plain directory; run 'prism-deploy migrate' first"
    [ "$(stamp_get "$b/PRISM_dev" commit)" = "$commit" ] || die "PRISM_dev is not at $commit; stage it and test first"
    ver=$(stamp_get "$b/PRISM_dev" version)
    rel=$b/prism_releases/$tag
    mkdir -p "$b/prism_releases"
    if [ -d "$rel" ]; then
        [ "$(stamp_get "$rel" commit)" = "$commit" ] || die "$rel exists with a different commit"
        say "release $tag already prepared"
    else
        rm -rf "$rel.tmp"
        rsync -a --exclude=__pycache__ "$b/PRISM_dev/" "$rel.tmp/"
        # Users cannot write __pycache__ into a release, so compile it once here.
        "$rel.tmp/vendor/cpython-3.8/bin/python3.8" -m compileall -q -x '/vendor/' "$rel.tmp" >/dev/null \
            || die "compileall failed in $rel.tmp"
        fix_perms "$rel.tmp"
        printf 'tag=%s\npromoted_at=%s\n' "$tag" "$(date '+%F %T')" >> "$rel.tmp/$STAMP"
        mv "$rel.tmp" "$rel"
        say "prepared prism_releases/$tag"
    fi
    check_tree "$rel" "$ver"
    ;;

switch)  # <base> <tag>: atomically point PRISM at prism_releases/<tag>
    b=$1 tag=$2
    [ -d "$b/prism_releases/$tag" ] || die "prism_releases/$tag not found"
    [ -L "$b/PRISM" ] || die "$b/PRISM is still a plain directory; run 'prism-deploy migrate' first"
    ln -sfn "prism_releases/$tag" "$b/PRISM.new"
    mv -T "$b/PRISM.new" "$b/PRISM"
    echo "$(date '+%F %T') $tag $(stamp_get "$b/PRISM" commit)" >> "$b/prism_releases/HISTORY"
    # End-to-end check through the root-owned symlink users actually run
    # (skipped when <base> is not the production base, e.g. a test base).
    if [ -x /usr/local/bin/prism ] &&
       [ "$(dirname "$(readlink -f /usr/local/bin/prism)")" = "$(readlink -f "$b/PRISM")" ]; then
        got=$(/usr/local/bin/prism --help 2>&1 | sed -n 's/^PRISM v\([^ ]*\) .*/\1/p' | head -1)
        say "PRISM -> prism_releases/$tag ; /usr/local/bin/prism reports v$got"
    else
        say "PRISM -> prism_releases/$tag"
    fi
    ;;

previous)  # <base>: the tag production ran before the current one
    h=$1/prism_releases/HISTORY
    cur=$(basename "$(readlink "$1/PRISM" 2>/dev/null)")
    [ -f "$h" ] && awk -v cur="$cur" '$3!=cur{t=$3} END{print t}' "$h" || true
    ;;

prune)  # <base> <keep>: drop old releases, never the current one or one in use
    b=$1 keep=$2 h=$1/prism_releases/HISTORY
    [ -f "$h" ] || exit 0
    cur=$(basename "$(readlink "$b/PRISM")")
    keepset=$(awk '{print $3}' "$h" | tac | awk '!s[$0]++' | head -n "$keep")
    for d in "$b"/prism_releases/*/; do
        t=$(basename "$d")
        [ "$t" = "$cur" ] && continue
        echo "$keepset" | grep -qx "$t" && continue
        # Sessions started before 'migrate' show <base>/PRISM/... in their
        # command line, not the release path, so a legacy tree is kept while
        # any of them is still running.
        if [ -n "$(running_from "$b/prism_releases/$t")" ] ||
           { [ "$(stamp_get "$d" commit)" = legacy ] && [ -n "$(running_from "$b/PRISM")" ]; }; then
            say "keeping $t (still in use)"
            continue
        fi
        rm -rf "${d%/}"
        say "removed old release $t"
    done
    ;;

migrate)  # <base>: one-time: plain PRISM directory -> prism_releases/v<VERSION> + symlink
    b=$1
    [ -L "$b/PRISM" ] && { say "already migrated (PRISM -> $(readlink "$b/PRISM"))"; exit 0; }
    [ -d "$b/PRISM" ] || die "$b/PRISM not found"
    ver=$(sed -n 's/^VERSION *= *"\(.*\)".*/\1/p' "$b/PRISM/config/app_config.py")
    [ -n "$ver" ] || die "cannot read VERSION from $b/PRISM/config/app_config.py"
    tag=v$ver
    mkdir -p "$b/prism_releases"
    [ -e "$b/prism_releases/$tag" ] && die "prism_releases/$tag already exists"
    # The legacy tree keeps its own vendor/ (running sessions use that path);
    # it has no commit stamp because it was deployed by hand.
    printf 'commit=legacy\ndescribe=%s (hand-deployed)\nversion=%s\ntag=%s\npromoted_at=%s\n' \
        "$tag" "$ver" "$tag" "$(date '+%F %T')" > "$b/PRISM/$STAMP"
    ln -s "prism_releases/$tag" "$b/PRISM.new"
    mv "$b/PRISM" "$b/prism_releases/$tag"
    mv -T "$b/PRISM.new" "$b/PRISM"
    echo "$(date '+%F %T') $tag legacy" >> "$b/prism_releases/HISTORY"
    say "PRISM -> prism_releases/$tag (migrated)"
    ;;

*)
    die "unknown command '$cmd'"
    ;;
esac
