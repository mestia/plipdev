#!/usr/bin/env bash
# run_all_checks.sh [group ...]     (no argument = all groups)
# Groups: baseline composite breakcomp singlerow dna rna altloc inscode hetstd
#         intra regions peptides large selfcons negative
# Env:    ROOT=/tmp/rc TOOLS=tools PY=python3 JOBS=4 JOBS_LARGE=2
set -u
ROOT=${ROOT:-/tmp/rc}
TOOLS=${TOOLS:-tools}
PY=${PY:-python3}
JOBS=${JOBS:-4}
JOBS_LARGE=${JOBS_LARGE:-2}
command -v parallel >/dev/null || { echo "GNU parallel not found"; exit 1; }
export ROOT TOOLS PY
export SHELL=$(command -v bash)
mkdir -p "$ROOT"
SUMMARY="$ROOT/summary.txt"; : > "$SUMMARY"
Q="$ROOT/jobs.tsv"; QL="$ROOT/jobs_large.tsv"; : > "$Q"; : > "$QL"

lc() { echo "$1" | tr 'A-Z' 'a-z'; }

# ---------- job bodies (run inside parallel workers) ----------
# check_one MODE NAME ARGS ID     (ARGS "-" means none)
check_one() {
  local mode=$1 name=$2 args=$3 id=$4 l t0 rc out
  [ "$args" = "-" ] && args=""
  l=$(lc "$id"); out="$ROOT/$name"; mkdir -p "$out"; t0=$(date +%s)
  $PY "$TOOLS/compare_routes.py" -i "$id" --out "$out" --plip-args="$args" \
      > "$out/$l.compare.txt" 2>&1
  rc=$?
  $PY -c "import lxml.etree, gemmi, openbabel" 2>/dev/null || {
    echo "ERROR: $PY cannot import lxml, gemmi and openbabel" >&2; exit 1; }
  [ -f "$TOOLS/compare_routes.py" ] && [ -f "$TOOLS/triage_routes.py" ] || {
    echo "ERROR: tools not found in $TOOLS (run from the repo root)" >&2; exit 1; }

  local el=$(( $(date +%s) - t0 ))
  if [ "$mode" = refuse ]; then
    if grep -q "cif route FAILED" "$out/$l.compare.txt"; then
      echo "$name $id OK (refused, ${el}s): $(grep -h -m1 'Error loading' "$out/$l/cif/run.log" 2>/dev/null | cut -c1-170)"
    else
      echo "$name $id UNEXPECTED: CIF route did not refuse (${el}s)"
    fi
    return 0
  fi
  if grep -q "route FAILED" "$out/$l.compare.txt"; then
    echo "$name $id FAILED (${el}s): $(grep -m1 'route FAILED' "$out/$l.compare.txt" | cut -c1-200)"
    return 0
  fi
  $PY "$TOOLS/triage_routes.py" "$out/$l/pdb" "$out/$l/cif" > "$out/$l.triage.txt" 2>&1
  local diff tally props
  diff=$(grep -m1 "differing contacts" "$out/$l.compare.txt")
  tally=$(sed -n '/== tally/,/== first/p' "$out/$l.triage.txt" | grep -E "LABEL|GEOM|ONLY" | tr -s ' ' | paste -sd';' -)
  props=$(grep -c "ligand properties differ" "$out/$l.triage.txt")
  echo "$name $id rc=$rc ${el}s | $diff | ligprops-differ-sites=$props | $tally"
}

# selfcons_one ID : needs the CIF downloaded by the selfcons_fetch jobs
selfcons_one() {
  local id=$1 l cif o pair a b
  l=$(lc "$id")
  cif="$ROOT/selfcons_fetch/$l/cif/$l.cif"
  [ -f "$cif" ] || { echo "selfcons $id: no cif ($cif)"; return 0; }
  o="$ROOT/selfcons/$l"; rm -rf "$o"; mkdir -p "$o"/{plain,norm,auth,gz,stdin}
  $PY -m plip.plipcmd -f "$cif" -x -o "$o/plain" >"$o/plain.log" 2>&1
  $PY -m plip.plipcmd -f "$cif" --cif-normalize -x -o "$o/norm" >"$o/norm.log" 2>&1
  $PY -m plip.plipcmd -f "$cif" --cif-normalize --cif-author-ids -x -o "$o/auth" >"$o/auth.log" 2>&1
  gzip -kc "$cif" > "$o/$l.cif.gz"
  $PY -m plip.plipcmd -f "$o/$l.cif.gz" --cif-normalize --cif-author-ids -x -o "$o/gz" >"$o/gz.log" 2>&1
  cat "$cif" | $PY -m plip.plipcmd -f - --cif-normalize --cif-author-ids -x -o "$o/stdin" >"$o/stdin.log" 2>&1
  for pair in "plain:norm" "norm:auth" "auth:gz" "auth:stdin"; do
    a=${pair%%:*}; b=${pair##*:}
    if ls "$o/$a"/*_report.xml >/dev/null 2>&1 && ls "$o/$b"/*_report.xml >/dev/null 2>&1; then
      $PY "$TOOLS/triage_routes.py" "$o/$a" "$o/$b" > "$o/${a}_vs_$b.txt" 2>&1
      echo "selfcons $id $a vs $b: exit=$? (norm vs auth: LABEL only expected)"
    else
      echo "selfcons $id $a vs $b: skipped (see $o/*.log)"
    fi
  done
  grep -h "<source_file>" "$o/gz"/*_report.xml "$o/stdin"/*_report.xml 2>/dev/null | sed "s/^/selfcons $id /"
}
export -f lc check_one selfcons_one

# ---------- queue helpers ----------
# add MODE NAME "ARGS" ID...   /   addl (heavy queue)
_add() { local f=$1 mode=$2 name=$3 args=$4; shift 4; [ -z "$args" ] && args="-"
         local id; for id in "$@"; do printf '%s\t%s\t%s\t%s\n' "$mode" "$name" "$args" "$id" >> "$f"; done; }
add()  { local m=$1 n=$2 a=$3; shift 3; _add "$Q"  "$m" "$n" "$a" "$@"; }
addl() { local m=$1 n=$2 a=$3; shift 3; _add "$QL" "$m" "$n" "$a" "$@"; }
run_queue() {   # run_queue FILE JOBS
  [ -s "$1" ] || return 0
  parallel --colsep '\t' -j "$2" --keep-order check_one {1} {2} {3} {4} :::: "$1" | tee -a "$SUMMARY"
}

# ---------- groups (enqueue only) ----------
g_baseline()  { add run baseline "" 1DMJ 1RS7 1I6P 1UGB 2NWO 3T84 3QM4 4IIN 3WJ7 4Q84 7VTD; }
g_composite() {
  add run composite_nuc   "" 1MND 3OS3 6GFU 5KU1 4FHW 6QIE 6Z19
  add run composite_sugar "" 1DEO 1SR0 3H9Y 5DJ6 4GWM 7LFR 2QC1 6HN4 4JM0
  add run composite_cov   "" 1NOK 2W7L 6Y4J 4XPS 3QPH
}
g_breakcomp() { add run breakcomposite "--breakcomposite" 1MND 6Z19 3OS3 5DJ6; }
g_singlerow() { add run singlerow "" 2HLV 1G68 3TPK 4NBP 5FY4 6EJS 5YO3 6XNJ 6QWD 7K4T 6WJY 1QE0 112L 4EIG; }
g_dna()       { add run dna "--dnareceptor" 1AWC 5Z7D 7VP3 7O56 3W3C 1EEL 5IYG 3E44 4KGC 6PL7 5XF6 7OT6 7PEV; }
g_rna()       { add run rna "--dnareceptor" 4YVK 5Z1I 1C2Q 7LJ3 6EVJ 8CTL; }
g_altloc()    {
  add run altloc_edge  "" 2H2W 5YVX 2B9X 3EHX 5RPE 7RPT 2HMA 3PHN 6Z19
  add run altloc_multi "" 5QDZ 7NUK 4NBP 4YN3
}
g_inscode()   {
  add run inscode  "" 1ANE 1XS7 209L 2HWM 1GOC 4HJ4 1PVT 1MRC 6DC4 5LPR 4NOC
  add run inscode_altloc "" 2GP9 5BZD 3QEG 2AIQ
}
g_hetstd()    { add run hetstd "" 1TYD 4BL6 4TVA 5JDW 5MQ5 3DNE 1D7K 3L87 2P17 1CSJ; }
g_intra()     {
  add run intra_A "--intra A" 171L 1JZB 5YAC 7WHN 5NED 1BE9
  add run intra_A_v "--intra A -v" 1JZB
}
g_regions()   {
  add run regions_single "--regions ({A:1-20},{A:60-80})" 171L
  add run regions_pair   "--regions ({A:1-20},{B:1-20})" 1BE9 1COS
  add run regions_list   "--regions [({A:1-20},{A:60-80}),({A:30-40})]" 171L
}
g_peptides()  {
  add run pep_B       "--peptides B" 1BE9 1J2X
  add run chains_AB   "--chains [[A],[B]]" 1BE9 1COS
  add run chains_AC_B "--chains [[A,C],[B]]" 1COS
  add run chains_A_BC "--chains [[A],[B,C]]" 1COS
}
g_large()     {   # all <= 26 asyms; heavy queue
  addl run large "" 7UWK 8D6Q 7A93 5TAT 7LJ3
  addl run large_dna "--dnareceptor" 6EVJ 7LJ3
}
g_selfcons()  { add run selfcons_fetch "" 1BE9 1COS 5DJ6 3H9Y 1C7K; WANT_SELFCONS=1; }
g_negative()  {
  add refuse neg_multimodel    "" 1D9M 1ARK 2KOD
  add refuse neg_gt26_asyms    "" 1F52 1MNF 6NDH 7SBR 4LNO 6WD6
  add refuse neg_gt26_dna      "--dnareceptor" 5X8P 7ELH 7UT1 6RWE
  add refuse neg_multichar     "" 6TMQ 7BGX 7KV4 8A3K 5TCU 6VZJ 6J40
  add refuse neg_nohydro       "--nohydro" 1BE9
  add refuse neg_keepmod       "--keepmod" 1BE9
  add refuse neg_altlocation   "--altlocation" 1BE9
  add refuse neg_unknown_chain "--chains [[A],[Q]]" 1BE9
  add refuse neg_region_typo   "--regions ({Q:1-20})" 1BE9
  add refuse neg_intra_none    "--intra Q" 1BE9
}

ALL_GROUPS="baseline composite breakcomp singlerow dna rna altloc inscode hetstd intra regions peptides large selfcons negative"
WANT_SELFCONS=0
for g in ${@:-$ALL_GROUPS}; do "g_$g"; done

echo "== queue: $(wc -l < "$Q") normal jobs (-j $JOBS), $(wc -l < "$QL") heavy jobs (-j $JOBS_LARGE)"
t0=$(date +%s)
run_queue "$Q"  "$JOBS"
run_queue "$QL" "$JOBS_LARGE"
if [ "$WANT_SELFCONS" = 1 ]; then
  parallel -j "$JOBS" --keep-order selfcons_one {} ::: 1BE9 1COS 5DJ6 3H9Y 1C7K | tee -a "$SUMMARY"
fi
echo; echo "== done in $(( $(date +%s) - t0 )) s; summary: $SUMMARY"

