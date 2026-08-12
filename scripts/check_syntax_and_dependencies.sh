#!/usr/bin/env bash

set -uo pipefail

ROOT="${1:-.}"
ROOT="$(realpath "$ROOT")"

FAIL=0
WARN=0

ok() {
    echo "[OK]   $*"
}

fail() {
    echo "[FAIL] $*"
    FAIL=$((FAIL + 1))
}

warn() {
    echo "[WARN] $*"
    WARN=$((WARN + 1))
}


echo "============================================================"
echo "REPOSITORY SYNTAX AND DEPENDENCY CHECK"
echo "============================================================"
echo "Repository: $ROOT"
echo


# ============================================================
# 1. Python syntax
# ============================================================

echo "------------------------------------------------------------"
echo "[1] Python syntax"
echo "------------------------------------------------------------"

python3 - "$ROOT" <<'PY'
from pathlib import Path
import ast
import sys

root = Path(sys.argv[1])

errors = []

files = sorted(root.rglob("*.py"))

for path in files:

    if ".git" in path.parts:
        continue

    try:
        text = path.read_text(
            encoding="utf-8"
        )

        ast.parse(
            text,
            filename=str(path),
        )

    except Exception as exc:

        errors.append(
            (
                path,
                exc,
            )
        )


print(
    f"Python files checked: {len(files)}"
)


if errors:

    print()

    for path, exc in errors:

        print(
            f"[PYTHON SYNTAX ERROR] {path}"
        )

        print(
            f"    {exc}"
        )

    sys.exit(1)


print(
    "[OK] All Python files passed syntax validation."
)
PY

if [[ $? -eq 0 ]]; then
    ok "Python syntax"
else
    fail "Python syntax errors found"
fi

echo


# ============================================================
# 2. Bash syntax
# ============================================================

echo "------------------------------------------------------------"
echo "[2] Bash syntax"
echo "------------------------------------------------------------"

BASH_ERROR=0
BASH_COUNT=0

while IFS= read -r -d '' script
do

    BASH_COUNT=$((BASH_COUNT + 1))

    if ! bash -n "$script"
    then
        echo "[BASH SYNTAX ERROR] $script"
        BASH_ERROR=1
    fi

done < <(
    find "$ROOT" \
        -type f \
        -name "*.sh" \
        -not -path "*/.git/*" \
        -print0
)


echo "Shell files checked: $BASH_COUNT"

if [[ "$BASH_ERROR" -eq 0 ]]
then
    ok "Bash syntax"
else
    fail "Bash syntax errors found"
fi

echo


# ============================================================
# 3. Python runtime
# ============================================================

echo "------------------------------------------------------------"
echo "[3] Python runtime"
echo "------------------------------------------------------------"

if command -v python3 >/dev/null 2>&1
then

    PYTHON_VERSION="$(
        python3 --version 2>&1
    )"

    ok "$PYTHON_VERSION"

else

    fail "python3 not found"

fi

echo


# ============================================================
# 4. Required Python packages
# ============================================================

echo "------------------------------------------------------------"
echo "[4] Python package availability"
echo "------------------------------------------------------------"

python3 - <<'PY'
import importlib.util
import sys


required = [
    "numpy",
    "pandas",
    "matplotlib",
]


missing = []


for package in required:

    spec = importlib.util.find_spec(
        package
    )

    if spec is None:

        print(
            f"[MISSING] {package}"
        )

        missing.append(
            package
        )

    else:

        module = __import__(
            package
        )

        version = getattr(
            module,
            "__version__",
            "unknown",
        )

        print(
            f"[OK] {package} {version}"
        )


if missing:

    print()

    print(
        "Missing Python packages:"
    )

    print(
        "  "
        + " ".join(
            missing
        )
    )

    sys.exit(1)
PY


if [[ $? -eq 0 ]]
then
    ok "Required Python packages available"
else
    fail "One or more Python packages are missing"
fi

echo


# ============================================================
# 5. Installed Python package consistency
# ============================================================

echo "------------------------------------------------------------"
echo "[5] Python environment consistency"
echo "------------------------------------------------------------"

if python3 -m pip --version >/dev/null 2>&1
then

    if python3 -m pip check
    then
        ok "pip dependency consistency"
    else
        fail "pip reports dependency conflicts"
    fi

else

    warn "pip is not available in this Python environment"

fi

echo


# ============================================================
# 6. External command-line dependencies
# ============================================================

echo "------------------------------------------------------------"
echo "[6] External command-line tools"
echo "------------------------------------------------------------"


check_command () {

    local command_name="$1"
    local requirement="$2"

    if command -v "$command_name" >/dev/null 2>&1
    then

        location="$(
            command -v "$command_name"
        )"

        echo "[OK]   $command_name"
        echo "       $location"

    else

        if [[ "$requirement" == "required" ]]
        then

            fail "$command_name not found"

        else

            warn "$command_name not found in CURRENT environment"

        fi

    fi
}


# Core preprocessing utilities
check_command bcftools required
check_command samtools required
check_command perl required

# Framework-specific executables.
# These normally live in separate Conda environments,
# therefore absence from the currently active environment
# is only a warning.
check_command truvari environment
check_command svanalyzer environment

echo


# ============================================================
# 7. Common Unix utilities
# ============================================================

echo "------------------------------------------------------------"
echo "[7] Unix utilities"
echo "------------------------------------------------------------"

for cmd in \
    awk \
    sed \
    grep \
    sort \
    uniq \
    find \
    wc \
    sha256sum \
    realpath

do

    if command -v "$cmd" >/dev/null 2>&1
    then
        ok "$cmd"
    else
        fail "$cmd not found"
    fi

done

echo


# ============================================================
# 8. Scan Python imports automatically
# ============================================================

echo "------------------------------------------------------------"
echo "[8] Imported Python modules detected in repository"
echo "------------------------------------------------------------"

python3 - "$ROOT" <<'PY'
from pathlib import Path
from collections import Counter
import ast
import sys


root = Path(
    sys.argv[1]
)


counter = Counter()


for path in root.rglob(
    "*.py"
):

    if ".git" in path.parts:
        continue

    try:

        tree = ast.parse(
            path.read_text(
                encoding="utf-8"
            )
        )

    except Exception:

        continue


    for node in ast.walk(
        tree
    ):

        if isinstance(
            node,
            ast.Import,
        ):

            for alias in node.names:

                top = (
                    alias.name
                    .split(".")[0]
                )

                counter[top] += 1


        elif (
            isinstance(
                node,
                ast.ImportFrom,
            )
            and node.module
        ):

            top = (
                node.module
                .split(".")[0]
            )

            counter[top] += 1


stdlib = set(
    sys.stdlib_module_names
)


third_party = sorted(
    module
    for module in counter
    if module not in stdlib
)


print(
    "Third-party modules:"
)


for module in third_party:

    print(
        f"  {module}"
    )


if not third_party:

    print(
        "  None"
    )
PY

echo


# ============================================================
# Final report
# ============================================================

echo "============================================================"
echo "FINAL RESULT"
echo "============================================================"

echo "FAIL: $FAIL"
echo "WARN: $WARN"


if [[ "$FAIL" -eq 0 ]]
then

    echo
    echo "STATUS: OK"

    exit 0

else

    echo
    echo "STATUS: CHECK REQUIRED"

    exit 1

fi
