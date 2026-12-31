#!/bin/bash -e

set -e

PYTHON=python3
PROMPT=sbsearch-v4
DEBUG=0

help() { echo "Usage: $0 [--python=<python3>] [--debug] [--prompt=<venv-prompt>] venv-location" 1>&2; exit 1; }

PARSED=$(getopt -o "hp:d" --long "help,python:,debug,prompt:" -- "$@")
if [ $? -ne 0 ]; then
        echo 'Terminating...' >&2
        exit 1
fi
eval set -- "$PARSED"
unset PARSED

while true; do
    case "$1" in
        "-h"|"--help")
            help
            exit
        ;;
        "-p"|"--python")
            PYTHON=$2
            shift 2
            continue
        ;;
        "--prompt")
            PROMPT=$2
            shift 2
            continue
        ;;
        "-d"|"--debug")
            DEBUG=1
            shift
            continue
        ;;
        "--")
            shift
            break
        ;;
        *)
            echo "Internal error" >&2
            exit 1
        ;;
    esac
done

if [ -z "$1" ]; then
    help
    exit 1
fi

read -p "Set virtual environment to ${1}? [y/N] " -n 1
if [[ $REPLY =~ ^[Yy]$ ]]; then
    echo ""
else
    echo "Aborted."
    exit 1
fi

test ! -e $1 && $PYTHON -m venv $1 --prompt=$PROMPT
source $1/bin/activate
python3 -m pip install -q -U pip setuptools wheel

bash build_s2.sh ${VIRTUAL_ENV}

# export LDFLAGS="-L${VIRTUAL_ENV}/lib -Wl,-rpath=${VIRTUAL_ENV}/lib"
# export CXXFLAGS="-I${VIRTUAL_ENV}/include"
# if [ $DEBUG -eq 0 ]; then
#     python3 -m pip install -e .[recommended]
# else
#     python3 -m pip install -e .[recommended,test,docs]
# fi

pushd .

cd build
test ! -e sbsearch && mkdir sbsearch
cd sbsearch

test ${DEBUG} -eq 1 && CMAKE_OPTIONS=-DCMAKE_BUILD_TYPE=debug
cmake ../.. -DCMAKE_PREFIX_PATH=${VIRTUAL_ENV} -DCMAKE_INSTALL_PREFIX=${VIRTUAL_ENV} ${CMAKE_OPTIONS}
make -j$(nproc)
make install

popd
