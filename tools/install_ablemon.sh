#!/bin/bash
# --------------------------------------------------------------------------- #
#    Install abLEMON for MCFLemonSolver                                       #
#                                                                             #
#    MCFLemonSolver uses the solvers of LEMON as they are maintained in       #
#    abLEMON, the fork of LEMON [see the README]. This script builds abLEMON  #
#    at its release 1.10.0 (--version another one), as a shared library and   #
#    without its tests, demos, tools and documentation, under a prefix        #
#    ($HOME/abLEMON by default) and with no root; it is idempotent, building  #
#    again only when the release has changed:                                 #
#                                                                             #
#        ./install_ablemon.sh [--prefix=<dir>] [--version=<ver>] [--jobs=<n>] #
#                             [--system] [--env-file=<file>]                  #
#                                                                             #
#    It needs git, CMake and a C++ compiler. With --system (when run as root  #
#    on Linux) it registers the library with ldconfig. On macOS it installs   #
#    or upgrades abLEMON from its Homebrew tap (dmeoli/ablemon), and --prefix #
#    and --version are not used. It accepts the arguments common to the       #
#    installers of the modules of SMS++ (also --backend, which it does not    #
#    use), exits with 0 when abLEMON is there, 1 on failure, 2 on a wrong     #
#    argument, and 3 out of Linux and macOS, and writes the prefix            #
#    (LEMON_ROOT), on Linux with the directory of its library (LIBDIR), into  #
#    the --env-file.                                                          #
#                                                                             #
#                                Donato Meoli                                 #
#                         Dipartimento di Informatica                         #
#                             Universita' di Pisa                             #
# --------------------------------------------------------------------------- #
set -Eeuo pipefail

# ----- BEGIN smspp installer helpers --------------------------------------- #
# The same in every tools/install_*.sh of the modules of SMS++, as the CI of  #
# the umbrella checks: the version marker, the set-aside of an installation   #
# replaced, and the clone at a pinned reference.                              #
# --------------------------------------------------------------------------- #

# the installation that an error puts back [see set_aside], and the one that
# it removes, if new
SMSPP_OLD=""
SMSPP_NEW=""
smspp_restore() {
  if [ -n "$SMSPP_NEW" ]; then
    rm -rf "$SMSPP_NEW"
  fi
  if [ -n "$SMSPP_OLD" ] && [ -d "${SMSPP_OLD}.old" ]; then
    rm -rf "$SMSPP_OLD"
    mv "${SMSPP_OLD}.old" "$SMSPP_OLD"
  fi
}
trap 'smspp_restore' ERR

# Whether the installation in $1 cannot be changed by this run (e.g., one
# made by root under /opt): it is then used as it is
read_only() {
  if [ -d "$1" ] && [ ! -w "$1" ]; then
    echo "$1 is not writable, so it is used as it is."
    return 0
  fi
  return 1
}

# Whether the installation in $1 is not at the version $2, i.e., whether to
# install it (again): the version is kept in its file .smspp-version, and an
# installation made before that file existed is taken to be at $2
version_differs() {
  [ -d "$1" ] || return 0
  read_only "$1" && return 1
  if [ ! -f "$1/.smspp-version" ]; then
    echo "$2" > "$1/.smspp-version"
    return 1
  fi
  [ "$(cat "$1/.smspp-version")" != "$2" ]
}

# Before an installation is made again, the old one is moved aside: it is
# removed once the new one is in place [see mark_version], and put back if
# the installation fails
set_aside() {
  SMSPP_NEW=$1
  if [ -d "$1" ]; then
    rm -rf "$1.old"
    mv "$1" "$1.old"
    SMSPP_OLD=$1
  fi
}

# The version $2 of the installation just made in $1, and the one it
# replaced removed
mark_version() {
  mkdir -p "$1"
  echo "$2" > "$1/.smspp-version"
  rm -rf "$1.old"
  SMSPP_OLD=""
  SMSPP_NEW=""
}

# Clone the repository $1 into $2, or bring the clone to the reference $3 (a
# tag or a commit, the pin of the installer, which --version overrides),
# and say whether there is something new to build (0) or not (1)
git_at() {
  local url=$1 dir=$2 ref=$3 fresh=0 before after
  read_only "$dir" && return 1
  if [ ! -d "$dir/.git" ]; then
    SMSPP_NEW=$dir
    git clone -q "$url" "$dir"
    fresh=1
  fi
  before=$(git -C "$dir" rev-parse HEAD)
  if ! git -C "$dir" rev-parse -q --verify "${ref}^{commit}" > /dev/null
  then
    git -C "$dir" fetch -q --tags --force origin
  fi
  git -C "$dir" checkout -q --detach "${ref}^{commit}"
  git -C "$dir" submodule update -q --init --recursive
  after=$(git -C "$dir" rev-parse HEAD)
  SMSPP_NEW=""
  [ "$fresh" -eq 1 ] || [ "$before" != "$after" ]
}

# The common arguments of every installer, in $prefix, $version, $jobs,
# $system, $env_file and $backend, the others left in the array rest; an
# unknown one is left to the installer, which exits with 2
prefix="" version="" jobs="" system=0 env_file="" backend=""
rest=()
for arg in "$@"; do
  case "$arg" in
    --prefix=*) prefix="${arg#*=}" ;;
    --version=*) version="${arg#*=}" ;;
    --jobs=*) jobs="${arg#*=}" ;;
    --system) system=1 ;;
    --env-file=*) env_file="${arg#*=}" ;;
    --backend=*) backend="${arg#*=}" ;;
    *) rest+=( "$arg" ) ;;
  esac
done
if [ -z "$jobs" ]; then
  jobs=$(getconf _NPROCESSORS_ONLN 2>/dev/null || echo 1)
fi

# Write KEY=VALUE into the env-file, if one is given: where the dependency
# is (<NAME>_ROOT), its libraries (LIBDIR) and its programs (BINDIR)
env_out() {
  if [ -n "$env_file" ]; then
    echo "$1=$2" >> "$env_file"
  fi
}
# ----- END smspp installer helpers ----------------------------------------- #

if [ "${#rest[@]}" -gt 0 ]; then
  echo "unknown argument: ${rest[0]}" >&2
  exit 2
fi
os=$(uname)
if [ "$os" != "Linux" ] && [ "$os" != "Darwin" ]; then
  echo "abLEMON is not installed on ${os}." >&2
  exit 3
fi

# git_at, with a new clone left as what an error removes [see
# smspp_restore] until this run ends, so that a build of it that fails is
# made again by the next run
follow() {
  local keep=$SMSPP_NEW fresh=0 rc=0
  [ -d "$2/.git" ] || fresh=1
  git_at "$@" || rc=$?
  SMSPP_NEW=$keep
  if [ "$fresh" -eq 1 ]; then
    SMSPP_NEW=$2
  fi
  return "$rc"
}

echo "Installing or updating abLEMON..."
if [ "$os" = "Darwin" ]; then
  brew install dmeoli/ablemon/ablemon
  brew upgrade dmeoli/ablemon/ablemon
  env_out LEMON_ROOT "$(brew --prefix ablemon)"
  exit 0
fi

# the latest release, which the recipes and the vcpkg registry of SMS++ pin
# as well [see packaging/third_party.py of the umbrella, whose bump moves
# them all]
version=${version:-1.10.0}
prefix=${prefix:-$HOME/abLEMON}
prefix=${prefix%/}
mkdir -p "$(dirname "$prefix")"
if follow https://github.com/dmeoli/abLEMON.git "$prefix" "$version"; then
  cd "$prefix"
  cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DBUILD_SHARED_LIBS=ON \
        -DCMAKE_INSTALL_PREFIX="$prefix" -DLEMON_BUILD_TESTS=NO \
        -DLEMON_BUILD_DEMOS=NO -DLEMON_BUILD_TOOLS=NO -DLEMON_BUILD_DOC=NO
  cmake --build build -j "$jobs"
  cmake --install build
  if [ "$system" -eq 1 ]; then
    echo "${prefix}/lib" > /etc/ld.so.conf.d/ablemon.conf
    ldconfig
  fi
else
  echo "abLEMON already at ${version}."
fi
env_out LEMON_ROOT "$prefix"
env_out LIBDIR "${prefix}/lib"
