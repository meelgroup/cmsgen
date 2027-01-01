#!/bin/bash
# Fetches the samplers and checkers we compare with. Usage: related/fetch.sh
set -e
cd "$(dirname "$0")"
get() {
    [ -d "$1" ] && return
    git init -q "$1"
    git -C "$1" fetch -q --depth 1 "$2" "$3"
    git -C "$1" checkout -q FETCH_HEAD
}
get urs_test https://github.com/serval-uni-lu/urs_test f3343b951ddfd23564cc59aa7b21cb4955b978ed
get Smarch https://github.com/jeho-oh/Smarch 2eeb94531bf11e39244e3bc1d15e021d48c722d7
get Kclause_Smarch https://github.com/jeho-oh/Kclause_Smarch d633e4507d797490ac51dd130bbd6539a00cc1c4
get sha1-sat https://github.com/msoos/sha1-sat 472498f0578ecf90e488f79295822fe33c2ea2b6

# 49 of their CNFs have the same 'p cnf' header twice
find urs_test/datasets/omega -name '*.cnf' -print0 | xargs -0 perl -ni -e 'print unless /^p cnf/ && $h{$ARGV}++'
