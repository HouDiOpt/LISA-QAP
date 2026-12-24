#!/bin/sh
# Build the LISA executables into bin/ and record their checksums.
set -eu
cd "$(dirname "$0")"
compiler=${CXX:-g++}
python=$(command -v python3 || command -v python) || {
    echo 'Python 3.10 or later required' >&2
    exit 1
}
case $("$compiler" --version | head -n 1) in
*clang*)
    echo "$compiler is Clang. GCC 11 or later is required (macOS: brew install gcc and set CXX to the g++-NN it installs)" >&2
    exit 1 ;;
esac
[ "$("$compiler" -dumpversion | cut -d. -f1)" -ge 11 ] || {
    echo 'GCC 11 or later required' >&2
    exit 1
}
if [ -n "${ARCH-}" ]; then
    march=-march=$ARCH
else
    case $(uname -m) in
    x86_64|amd64) march=-march=native ;;
    *) march= ;;
    esac
fi
echo "Compiler: $("$compiler" --version | head -n 1)"
mkdir -p bin
compile() {
    output=$1
    shift
    "$compiler" -std=c++17 -O3 $march "$@" -o "bin/$output"
}
for tool in search lists cube wide check; do
    compile "lisa_$tool" "src/lisa_$tool.cpp"
done
for tool in search lists; do
    compile "lisa_${tool}_extended" -DEXTENDED "src/lisa_$tool.cpp"
done
compile lisa_pilot -fopenmp src/lisa_pilot.cpp
"$python" - <<'END'
import hashlib, pathlib
b = pathlib.Path('bin')
rows = [f'{hashlib.sha256(p.read_bytes()).hexdigest()}  {p.name}' for p in sorted(b.glob('lisa_*'))]
(b/'SHA256SUMS').write_text('\n'.join(rows) + '\n')
END
cat > bin/lisa <<'END'
#!/bin/sh
here=$(cd "$(dirname "$0")" && pwd)
exec "$(command -v python3 || command -v python)" -IB "$here/../lisa" "$@"
END
chmod +x bin/lisa
echo "Built LISA in $(pwd)/bin"
