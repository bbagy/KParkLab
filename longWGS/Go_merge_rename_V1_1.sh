#!/usr/bin/env bash
# Go_merge_rename_V1_1.sh
# Step 1: Merge per-barcode fastq.gz files into single files
# Step 2: Name each merged file by its sample name from a map file
# V1_1: the map file is read by a strict parser (Excel / Windows / Mac / CSV safe).
#       Anything ambiguous stops the run before merging.

set -euo pipefail

INPUT_DIR=""
OUTPUT_DIR=""
MAP_FILE=""
DRYRUN=false
MERGE_UNTIL_SIZE=""
MERGE_UNTIL_BYTES=0

usage() {
    cat <<'EOF'
Usage:
  bash Go_merge_rename.sh -i INPUT_DIR -o OUTPUT_DIR -m MAP_FILE [-n] [--merge-until-size 200M]
  bash Go_merge_rename.sh -h

Description:
  Merge per-barcode FASTQ files into one FASTQ per sample, named by the map
  file. Only barcodes listed in the map are merged; other barcode folders
  in INPUT_DIR are left alone.
  If --merge-until-size is given, files are merged whole-file at a time until
  the cumulative compressed size reaches or exceeds the requested limit.
  Files are never cut mid-gzip file.

Options:
  -i INPUT_DIR   directory containing per-barcode subdirectories (e.g. fastq_pass/)
  -o OUTPUT_DIR  output directory for merged fastq.gz files
  -m MAP_FILE    barcode <-> sample table (.txt .tsv .csv .xlsx)
  --merge-until-size SIZE
                 merge whole .fastq.gz files until SIZE is reached
                 examples: 200M, 500M, 1G
  -n             dry-run only (checks the map file and prints the plan)
  -h             show this help

Map file:
  One barcode and one sample name per row, in any column order:
      KP0011    barcode01          barcode01,KP0011          1,KP0011,barcode01,E. coli
  - Excel .xlsx, CSV, CSV UTF-8, Unicode Text, tab/comma/semicolon/space
    separated, Windows/Mac line endings, no newline at the end, blank lines,
    # comment lines, extra columns, any header row: all read.
  - Barcode cell: barcode5, barcode05, Barcode 05, BC05, NB05, or a plain number 1-96.
  - Sample cell: the first cell with letters (or the only other cell).
    Spaces and symbols in a sample name become "_" (KP 0011 -> KP_0011).
  - The run stops before merging if a barcode or a sample appears twice with
    different partners, a sample name has non-English letters, or a row has
    no clear barcode/sample cell. The table printed first shows what was read.

Examples:
  bash Go_merge_rename.sh -i fastq_pass -o merged_fastqs -m samples_barcodes.txt -n
  bash Go_merge_rename.sh -i fastq_pass -o merged_fastqs -m samples_barcodes.txt
  bash Go_merge_rename.sh -i fastq_pass -o merged_fastqs -m samples_barcodes.xlsx --merge-until-size 500M
EOF
    exit "${1:-1}"
}

parse_size_to_bytes() {
    local raw="${1:-}"
    local num suffix
    if [[ ! "$raw" =~ ^([0-9]+)([KMG]?)$ ]]; then
        echo "ERROR: invalid size '$raw'. Use values like 200M, 500M, 1G, 800K." >&2
        exit 1
    fi
    num="${BASH_REMATCH[1]}"
    suffix="${BASH_REMATCH[2]}"
    case "$suffix" in
        K) echo $((num * 1024)) ;;
        M) echo $((num * 1024 * 1024)) ;;
        G) echo $((num * 1024 * 1024 * 1024)) ;;
        "") echo "$num" ;;
        *)
            echo "ERROR: unsupported size suffix in '$raw'." >&2
            exit 1
            ;;
    esac
}

file_size_bytes() {
    local f="$1"
    if stat -c %s "$f" >/dev/null 2>&1; then
        stat -c %s "$f"
    else
        stat -f %z "$f"
    fi
}

while [[ $# -gt 0 ]]; do
    case "$1" in
        -i)
            INPUT_DIR="${2:-}"
            shift 2
            ;;
        -o)
            OUTPUT_DIR="${2:-}"
            shift 2
            ;;
        -m)
            MAP_FILE="${2:-}"
            shift 2
            ;;
        -n)
            DRYRUN=true
            shift
            ;;
        --merge-until-size)
            [[ $# -ge 2 ]] || { echo "ERROR: --merge-until-size requires a value." >&2; exit 1; }
            MERGE_UNTIL_SIZE="$2"
            MERGE_UNTIL_BYTES="$(parse_size_to_bytes "$2")"
            shift 2
            ;;
        -h|--help)
            usage 0
            ;;
        *)
            echo "ERROR: unknown argument: $1" >&2
            usage 1
            ;;
    esac
done

[ -z "$INPUT_DIR" ] || [ -z "$OUTPUT_DIR" ] || [ -z "$MAP_FILE" ] && usage

[ -d "$INPUT_DIR" ] || { echo "ERROR: INPUT_DIR not found: $INPUT_DIR"; exit 1; }
[ -f "$MAP_FILE"  ] || { echo "ERROR: MAP_FILE not found: $MAP_FILE";   exit 1; }

if $DRYRUN; then
    echo "=== DRY-RUN MODE (pass without -n to apply) ==="
else
    echo "=== EXECUTE MODE ==="
fi
if [[ -n "$MERGE_UNTIL_SIZE" ]]; then
    echo "=== MERGE LIMIT: $MERGE_UNTIL_SIZE (${MERGE_UNTIL_BYTES} bytes) ==="
fi
echo ""


# ── load map: MAP[barcode_folder]=sample_name ───────────────────────────────
# The parser prints "folder<TAB>sample" lines on stdout and all messages on stderr.
# It exits non-zero on any problem, and then nothing is merged.
parse_map() {
    python3 - "$@" <<'PY'
import sys, os, re, csv, io, unicodedata
from collections import Counter

map_file, input_dir, output_dir = sys.argv[1:4]

def die(msg):
    print(f"ERROR (map file): {msg}", file=sys.stderr)
    print("Nothing was merged. Fix the map file and run again.", file=sys.stderr)
    sys.exit(1)

def warn(msg):
    print(f"WARNING: {msg}", file=sys.stderr)

EDGE = " \t       ​‌‍⁠　﻿"
BARCODE = re.compile(r"^(?:barcode|bc|nb)[ _-]?0*(\d+)$", re.I)
NUMBER = re.compile(r"^0*(\d+)$")
SAMPLE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9._-]*$")
HEAD_BC = {"barcode", "barcodes", "barcodeid", "barcodename", "bc", "old", "oldname",
           "current", "currentname", "source", "from"}
HEAD_SM = {"sample", "samples", "samplename", "sampleid", "new", "newname", "name",
           "isolate", "isolateid", "strain", "target", "to"}

def clean(v):
    return v.strip(EDGE)

def head_key(v):
    return re.sub(r"[^a-z0-9]", "", v.lower())

def shown(cells):
    return " | ".join(repr(c) for c in cells)

# 1. read rows as (line number, [cells]) ─────────────────────────────────────
with open(map_file, "rb") as fh:
    raw = fh.read()
rows, fmt = [], ""

if raw[:4] == b"\xd0\xcf\x11\xe0":
    die("this is an old Excel .xls workbook. In Excel: Save As -> .xlsx or 'CSV UTF-8', then use that file.")
elif raw[:4] == b"PK\x03\x04":
    try:
        import openpyxl
    except ImportError:
        die("this is an Excel workbook but python3 'openpyxl' is not installed. Save it as 'CSV UTF-8' and use the .csv.")
    try:
        wb = openpyxl.load_workbook(io.BytesIO(raw), read_only=True, data_only=True)
        wf = openpyxl.load_workbook(io.BytesIO(raw), read_only=True, data_only=False)
    except Exception as e:
        die(f"cannot open Excel workbook ({type(e).__name__}: {e}). Save it as 'CSV UTF-8' and use the .csv.")
    ws = wb.worksheets[0]
    if len(wb.worksheets) > 1:
        warn(f"workbook has {len(wb.worksheets)} sheets; only the first sheet '{ws.title}' is read.")
    formulas = wf.worksheets[0].iter_rows(values_only=True)
    for i, r in enumerate(ws.iter_rows(), 1):
        fr = next(formulas, ())
        cells = []
        for k, cell in enumerate(r):
            v = getattr(cell, "value", None)
            nf = getattr(cell, "number_format", "General") or "General"
            f = fr[k] if k < len(fr) else None
            if v is None and isinstance(f, str) and f.startswith("="):
                die(f"row {i}, column {k + 1}: formula {f!r} has no saved value. "
                    "Open the file in Excel, type the value instead of the formula, and save.")
            if v is None:
                cells.append("")
            elif isinstance(v, bool):
                die(f"row {i}: cell value {v} is TRUE/FALSE, not a name.")
            elif isinstance(v, (int, float)):
                if isinstance(v, float) and not v.is_integer():
                    die(f"row {i}, column {k + 1}: number {v} is not a whole number. Format the column as Text.")
                if re.fullmatch(r"0+", nf):            # shown with leading zeros, e.g. 00123
                    cells.append(str(int(v)).zfill(len(nf)))
                elif nf in ("General", "0", "@"):
                    cells.append(str(int(v)))
                else:
                    die(f"row {i}, column {k + 1}: number {v} is shown with Excel format {nf!r}. "
                        "Format the column as Text, retype it, and save.")
            elif isinstance(v, str):
                cells.append(v)
            else:
                die(f"row {i}: cell value {v!r} is not text (Excel turned it into a date?). "
                    "Format the column as Text, retype it, and save again.")
        rows.append((i, cells))
    fmt = f"Excel workbook, sheet '{ws.title}'"
else:
    if raw[:2] in (b"\xff\xfe", b"\xfe\xff"):
        try:
            text, enc = raw.decode("utf-16"), "UTF-16"
        except UnicodeDecodeError:
            die("file looks like UTF-16 but is damaged. In Excel: Save As -> 'CSV UTF-8'.")
    elif b"\x00" in raw:
        die("file contains NUL bytes (UTF-16 without BOM, or not a text file). "
            "In Excel: Save As -> 'CSV UTF-8' or 'Tab delimited Text'.")
    else:
        enc = "UTF-8"
        if raw[:3] == b"\xef\xbb\xbf":
            raw, enc = raw[3:], "UTF-8 with BOM"
        try:
            text = raw.decode("utf-8")
        except UnicodeDecodeError:
            # Windows "CSV" from Excel: not UTF-8. Sample names must be plain A-Z/0-9, so reading
            # the bytes as Latin-1 cannot put a wrong name through; non-English letters stop below.
            text, enc = raw.decode("latin-1"), "not UTF-8, read as Latin-1"
    ends = "CRLF" if "\r\n" in text else ("CR" if "\r" in text else "LF")
    text = text.replace("\r\n", "\n").replace("\r", "\n")
    lines = text.split("\n")

    # Excel may write "sep=;" as the first line
    delim = None
    first = next((k for k, l in enumerate(lines) if clean(l)), None)
    if first is not None and re.fullmatch(r"sep=(.)", clean(lines[first])):
        delim = clean(lines[first])[4]
        lines[first] = ""
    body = [re.sub(r'"[^"]*"', "", l) for l in lines if clean(l) and not clean(l).startswith("#")]
    if delim is None:
        for d in ("\t", ",", ";"):
            if any(d in l for l in body):
                delim = d
                break
    if delim is None or delim == " ":
        for i, l in enumerate(lines, 1):
            parts = l.split()
            if len(parts) > 2 and not clean(l).startswith("#"):
                die(f"line {i}: {l.strip()!r} has {len(parts)} words separated by spaces; cannot tell "
                    "where the sample name ends. Separate barcode and sample with a tab or comma.")
            rows.append((i, parts))
        dname = "spaces"
    else:
        rd = csv.reader(io.StringIO("\n".join(lines), newline=""), delimiter=delim, strict=True)
        try:
            for cells in rd:
                rows.append((rd.line_num, cells))
        except csv.Error as e:
            die(f"line {rd.line_num}: broken quotes ({e}). Check quote marks \" in that line.")
        dname = {"\t": "tab", ",": "comma", ";": "semicolon"}.get(delim, repr(delim))
    fmt = f"text {enc}, {ends} line ends, {dname}-separated"

# 2. drop blank / comment rows, find header ──────────────────────────────────
recs = []
for i, cells in rows:
    cells = [clean(c) for c in cells]
    if not any(cells) or cells[0].startswith("#"):
        continue
    recs.append((i, cells))
if not recs:
    die("no rows found.")

def is_bc(c):
    return bool(BARCODE.fullmatch(c))

def is_num(c):          # plain barcode number such as 5 or 05 (1-96)
    return bool(NUMBER.fullmatch(c)) and 1 <= int(c) <= 96

notes = []              # things the user should see in the table
bc_col = sm_col = None
from_header = False     # True when a known header named the columns
i0, c0 = recs[0]
if not any(is_bc(c) or is_num(c) for c in c0):
    keys = [head_key(c) for c in c0]
    bcs = [k for k, h in enumerate(keys) if h in HEAD_BC]
    sms = [k for k, h in enumerate(keys) if h in HEAD_SM]
    if len(bcs) == 1 and len(sms) == 1:
        bc_col, sm_col = bcs[0], sms[0]
        from_header = True
    else:
        notes.append(f"line {i0} has no barcode, used as a header: {shown(c0)}")
    recs = recs[1:]
if not recs:
    die("no data rows after the header line.")

# 3. find barcode and sample cell in each row ────────────────────────────────
def pick(cells):
    """(barcode column, sample column) for one row, or None"""
    idx = [k for k, c in enumerate(cells) if c]
    bcs = [k for k in idx if is_bc(cells[k])]
    if len(bcs) > 1:
        return None
    if not bcs:
        bcs = [k for k in idx if is_num(cells[k])]
        if len(bcs) != 1:
            return None
    b = bcs[0]
    rest = [k for k in idx if k != b]
    words = [k for k in rest if re.search(r"[A-Za-z]", cells[k])]
    if words:
        return b, words[0]
    return (b, rest[0]) if len(rest) == 1 else None

if bc_col is None:
    picks = Counter(p for p in (pick(c) for _, c in recs) if p)
    if not picks:
        die("no row has exactly one barcode cell (barcode05, BC05, NB05 or a number 1-96). "
            f"First row: {shown(recs[0][1])}")
    bc_col, sm_col = picks.most_common(1)[0][0]

DASH = dict.fromkeys(map(ord, "‐‑‒–—―−"), "-")
def fix_name(i, s):
    s = s.translate(DASH)
    for ch in s:
        if ord(ch) > 127 and unicodedata.category(ch).startswith("L"):
            die(f"line {i}: sample name {s!r} has non-English letters ({ch!r}). Use letters A-Z, digits, . _ -")
    t = re.sub(r"[^A-Za-z0-9._-]+", "_", s).strip("_.-")
    if not t:
        die(f"line {i}: sample name {s!r} has no usable letters or digits.")
    if len(t) > 100:
        die(f"line {i}: sample name is longer than 100 characters.")
    if t != s:
        notes.append(f"line {i}: sample name {s!r} changed to {t!r} (only letters, digits, . _ - are safe in file names)")
    return t

entries = []   # (line, barcode_number, sample)
extra_cols = set()
for i, cells in recs:
    bk, sk = bc_col, sm_col
    if sum(1 for c in cells if is_bc(c)) > 1:
        die(f"line {i}: more than one barcode in one row: {shown(cells)}.")
    if not from_header:
        own = pick(cells)
        nvals = sum(1 for c in cells if c)
        if own is None:
            die(f"line {i}: cannot tell which cell is the barcode and which is the sample: {shown(cells)}.")
        if own != (bk, sk):
            if nvals == 2:
                bk, sk = own      # a two-value row in the other column order: still unambiguous
            else:
                die(f"line {i}: columns are arranged differently from the other rows: {shown(cells)}. "
                    "Add a header row (barcode, sample) or remove the extra columns.")
        extra_cols |= {k for k, c in enumerate(cells) if c and k not in (bk, sk)}
    b = cells[bk] if bk < len(cells) else ""
    s = cells[sk] if sk < len(cells) else ""
    m = BARCODE.fullmatch(b) or (NUMBER.fullmatch(b) if is_num(b) else None)
    if not m:
        die(f"line {i}: column {bk + 1} should hold the barcode but has {b!r} (row: {shown(cells)}).")
    if not s:
        die(f"line {i}: column {sk + 1} should hold the sample name but is empty (row: {shown(cells)}).")
    if is_bc(s):
        die(f"line {i}: sample cell {s!r} looks like a barcode (row: {shown(cells)}).")
    entries.append((i, int(m.group(1)), fix_name(i, s)))

if extra_cols:
    notes.append(f"extra column(s) {', '.join(str(k + 1) for k in sorted(extra_cols))} ignored; "
                 f"sample names taken from column {sm_col + 1}")

by_bc, by_sm = {}, {}
for i, n, s in entries:
    if n in by_bc:
        j, t = by_bc[n]
        if t != s:
            die(f"barcode {n} is given twice with different samples: line {j} {t!r}, line {i} {s!r}.")
        notes.append(f"line {i} repeats line {j} (barcode {n} -> {s}); used once")
        continue
    if s in by_sm:
        die(f"sample {s!r} is given to two barcodes: line {by_sm[s][0]} (barcode {by_sm[s][1]}) "
            f"and line {i} (barcode {n}).")
    by_bc[n] = (i, s)
    by_sm[s] = (i, n)

# 4. match to barcode folders in INPUT_DIR ───────────────────────────────────
folders = {}       # barcode number -> folder name
has_fq = set()     # folders with at least one .fastq.gz
for name in sorted(os.listdir(input_dir)):
    p = os.path.join(input_dir, name)
    if "barcode" not in name or not os.path.isdir(p):
        continue
    if any(f.endswith(".fastq.gz") and not f.startswith("._") and os.path.isfile(os.path.join(p, f))
           for f in os.listdir(p)):
        has_fq.add(name)
    m = re.match(r"^barcode0*(\d+)$", name, re.I)
    if m:
        n = int(m.group(1))
        if n in folders:
            die(f"INPUT_DIR has two folders for barcode {n}: {folders[n]} and {name}.")
        folders[n] = name

out = {}
for n, (i, s) in sorted(by_bc.items()):
    if n not in folders:
        warn(f"line {i}: barcode {n} ({s}) has no folder in {input_dir}; skipped.")
        continue
    if folders[n] not in has_fq:
        warn(f"line {i}: {folders[n]} ({s}) has no .fastq.gz files; skipped.")
    out[folders[n]] = s
if not out:
    die(f"none of the barcodes in the map has a folder in {input_dir}.")

# 5. report ──────────────────────────────────────────────────────────────────
print(f"Map file : {map_file} ({fmt}; barcode = column {bc_col + 1}, sample = column {sm_col + 1})", file=sys.stderr)
for n_ in notes:
    print(f"NOTE: {n_}", file=sys.stderr)
print(f"Rows     : {len(by_bc)} barcode -> sample", file=sys.stderr)
for n, (i, s) in sorted(by_bc.items()):
    f = folders.get(n, "(no folder)")
    print(f"  line {i:<4} {f:<14} -> {s}", file=sys.stderr)
unmapped = sorted(f for f in has_fq if f not in out)
if unmapped:
    print(f"Not in map, not merged ({len(unmapped)}): " + " ".join(unmapped), file=sys.stderr)
for f, s in out.items():
    if os.path.exists(os.path.join(output_dir, s + ".fastq.gz")):
        warn(f"{output_dir}/{s}.fastq.gz already exists; {f} will be skipped.")
    if os.path.exists(os.path.join(output_dir, f + ".fastq.gz")):
        warn(f"{output_dir}/{f}.fastq.gz is left from an earlier run without the sample name; "
             f"this run writes {s}.fastq.gz. Remove the old file when no longer needed.")

for f, s in out.items():
    print(f"{f}\t{s}")
PY
}

command -v python3 >/dev/null || { echo "ERROR: python3 is required to read the map file." >&2; exit 1; }
map_tsv="$(parse_map "$MAP_FILE" "$INPUT_DIR" "$OUTPUT_DIR")" || exit 1

declare -A MAP
while IFS=$'\t' read -r old_name new_name; do
    [[ -n "$old_name" ]] && MAP["$old_name"]="$new_name"
done <<< "$map_tsv"
echo "Loaded ${#MAP[@]} rename mappings (barcode folder → sample)"
echo ""

# ── Step 1: Merge + rename immediately ───────────────────────────────────────
echo "── Step 1: Merge + rename ───────────────────────────"
$DRYRUN || mkdir -p "$OUTPUT_DIR"

for barcode in $(ls "$INPUT_DIR" | grep barcode | sort); do
    src_dir="$INPUT_DIR/$barcode"
    [ -d "$src_dir" ] || continue

    # ._* files are Mac metadata copies (made on exFAT/USB disks), not FASTQ
    mapfile -t fastq_files < <(find "$src_dir" -maxdepth 1 -type f -name "*.fastq.gz" ! -name "._*" | sort)
    n_files="${#fastq_files[@]}"
    if [ "$n_files" -eq 0 ]; then
        echo "  [SKIP] $barcode : no fastq.gz files"
        continue
    fi

    target_name="${MAP[$barcode]:-}"
    [ -n "$target_name" ] || continue   # only barcodes listed in the map are merged
    out="$OUTPUT_DIR/${target_name}.fastq.gz"
    if [ -f "$out" ]; then
        echo "  [SKIP-exists] $out"
        continue
    fi

    selected_files=()
    selected_count=0
    cumulative_bytes=0

    for f in "${fastq_files[@]}"; do
        selected_files+=("$f")
        selected_count=$((selected_count + 1))
        cumulative_bytes=$((cumulative_bytes + $(file_size_bytes "$f")))
        if [[ "$MERGE_UNTIL_BYTES" -gt 0 && "$cumulative_bytes" -ge "$MERGE_UNTIL_BYTES" ]]; then
            break
        fi
    done

    if [[ "$selected_count" -eq "$n_files" ]]; then
        echo "  MERGE: $barcode -> ${target_name}.fastq.gz (${selected_count}/${n_files} files, max possible; bytes=$cumulative_bytes)"
    else
        echo "  MERGE: $barcode -> ${target_name}.fastq.gz (${selected_count}/${n_files} files, bytes=$cumulative_bytes, limit=$MERGE_UNTIL_BYTES)"
    fi

    if ! $DRYRUN; then
        cat "${selected_files[@]}" > "$out"
    fi
done
echo ""

if $DRYRUN; then
    echo "Dry-run complete. Re-run without -n to apply."
else
    echo "Done."
    echo ""
    echo "Merged files in final names: $OUTPUT_DIR"
    ls "$OUTPUT_DIR"/*.fastq.gz 2>/dev/null | sort | xargs -I{} basename {}
fi
