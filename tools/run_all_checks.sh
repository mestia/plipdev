#!/usr/bin/env bash
# run_all_checks.sh [group ...]     (no argument = all groups)
# Groups: pdbregress baseline composite breakcomp singlerow dna rna altloc
#         inscode hetstd intra regions peptides large selfcons negative
# Env:    ROOT=/tmp/rc  TOOLS=tools  MASTER=master  PY=python3
set -u
ROOT=${ROOT:-/tmp/rc}
TOOLS=${TOOLS:-tools}
MASTER=${MASTER:-master}
PY=${PY:-python3}
mkdir -p "$ROOT"
SUMMARY="$ROOT/summary.txt"; : > "$SUMMARY"

lc() { echo "$1" | tr 'A-Z' 'a-z'; }

# run_group NAME "PLIP_ARGS" ID...
#   compare_routes -i for each ID, then triage_routes (A = PDB, B = CIF, so
#   B_ONLY means CIF-only). --plip-args=... with "=" is required, because the
#   value may start with "--".
run_group() {
  local name=$1 args=$2; shift 2
  local out="$ROOT/$name"; mkdir -p "$out"
  echo "######## group $name  args='$args'  ids: $*"
  for id in "$@"; do
    local l; l=$(lc "$id")
    $PY "$TOOLS/compare_routes.py" -i "$id" --out "$out" --plip-args="$args" \
        > "$out/$l.compare.txt" 2>&1
    local rc=$?
    if grep -q "route FAILED" "$out/$l.compare.txt"; then
      local why; why=$(grep "route FAILED" "$out/$l.compare.txt" | head -1)
      echo "$name $id REFUSED/FAILED: $why" | tee -a "$SUMMARY"
      continue
    fi
    if [ -d "$out/$l/pdb" ] && [ -d "$out/$l/cif" ]; then
      $PY "$TOOLS/triage_routes.py" "$out/$l/pdb" "$out/$l/cif" \
          > "$out/$l.triage.txt" 2>&1
    fi
    local diff; diff=$(grep -m1 "differing contacts: CIF only" "$out/$l.compare.txt")
    local tally; tally=$(sed -n '/== tally/,/== first/p' "$out/$l.triage.txt" 2>/dev/null \
                         | grep -E "LABEL|GEOM|ONLY" | tr -s ' ' | paste -sd';' -)
    local props; props=$(grep -c "ligand properties differ" "$out/$l.triage.txt" 2>/dev/null)
    echo "$name $id rc=$rc | $diff | ligprops-differ-sites=${props:-0} | $tally" | tee -a "$SUMMARY"
  done
}

# expect_refusal NAME "PLIP_ARGS" ID...   : the CIF route must fail, the log says why
expect_refusal() {
  local name=$1 args=$2; shift 2
  local out="$ROOT/$name"; mkdir -p "$out"
  for id in "$@"; do
    $PY "$TOOLS/compare_routes.py" -i "$id" --out "$out" --plip-args="$args" \
        > "$out/$(lc "$id").compare.txt" 2>&1
    if grep -q "cif route FAILED" "$out/$(lc "$id").compare.txt"; then
      local msg; msg=$(grep -h -m1 -E "Error loading|UnsupportedCif|error" \
                       "$out/$(lc "$id")/cif/run.log" 2>/dev/null | cut -c1-160)
      echo "$name $id OK (refused): $msg" | tee -a "$SUMMARY"
    else
      echo "$name $id UNEXPECTED: CIF route did not refuse" | tee -a "$SUMMARY"
    fi
  done
}

g_pdbregress() {   # PDB route only: branch vs master, no CIF involved
  local wt=/tmp/plip_master
  git worktree add -f "$wt" "$MASTER" 2>/dev/null || true
  for id in 6LZH 1HPX 1HVI 1OSN 2NDO 3EMS 1GYX 6Z19; do
    local l; l=$(lc "$id"); local o="$ROOT/pdbregress/$l"
    mkdir -p "$o/master" "$o/branch"
    (cd "$wt" && PYTHONPATH="$wt" PYTHONHASHSEED=0 $PY -m plip.plipcmd -i "$id" -x -o "$o/master") >"$o/master.log" 2>&1
    PYTHONHASHSEED=0 $PY -m plip.plipcmd -i "$id" -x -o "$o/branch" >"$o/branch.log" 2>&1
    $PY "$TOOLS/triage_routes.py" "$o/branch" "$o/master" > "$o/triage.txt" 2>&1
    echo "pdbregress $id exit=$? (0 = identical to master)" | tee -a "$SUMMARY"
  done
}

g_baseline()  { run_group baseline "" 1DMJ 1RS7 1I6P 1UGB 2NWO 3T84 3QM4 5C3R 4IIN 3WJ7 4Q84 7VTD; }
g_composite() {
  run_group composite_nuc   "" 1MND 3OS3 6GFU 5KU1 4FHW 6QIE 6Z19
  run_group composite_sugar "" 1DEO 1SR0 3H9Y 5DJ6 4GWM 7LFR 2QC1 6HN4 4JM0
  run_group composite_cov   "" 1NOK 2W7L 6Y4J 4XPS 3QPH
}
g_breakcomp() { run_group breakcomposite "--breakcomposite" 1MND 6Z19 3OS3 5DJ6; }
g_singlerow() { run_group singlerow "" 2HLV 1G68 3TPK 4NBP 5FY4 6EJS 5YO3 6XNJ 6QWD 7K4T 6WJY 1QE0 112L 4EIG; }
g_dna()       { run_group dna "--dnareceptor" 1AWC 5Z7D 7VP3 7O56 3W3C 1EEL 5IYG 3E44 4KGC 6PL7 5XF6 7OT6 7UT1 6RWE; }
g_rna()       { run_group rna "--dnareceptor" 4YVK 5Z1I 1C2Q 7ELH 6WD6; }
g_altloc()    {
  run_group altloc_edge  "" 2H2W 5YVX 2B9X 3EHX 5RPE 7RPT 2HMA 3PHN 6Z19
  run_group altloc_multi "" 5QDZ 7NUK 4NBP 1GYX 4YN3
}
g_inscode()   {
  run_group inscode  "" 1ANE 1XS7 209L 2HWM 1GOC 4HJ4 1PVT 1MRC 6MTN 6DC4 5LPR 4NOC
  run_group inscode_altloc "" 2GP9 5BZD 3QEG 2AIQ
}
g_hetstd()    {
  run_group hetstd "" 1TYD 4BL6 4TVA 5JDW 5MQ5 6CSE 3DNE 1D7K 3L87 2P17 1CSJ
}
g_intra()     {
  run_group intra_A "--intra A" 171L 1JZB 5YAC 7WHN 5NED 1BE9
  run_group intra_A_hbond "--intra A -v" 1JZB
}
g_regions()   {
  run_group regions_single "--regions ({A:1-20},{A:60-80})" 171L
  run_group regions_pair   "--regions ({A:1-20},{B:1-20})" 1BE9 1COS
  run_group regions_list   "--regions [({A:1-20},{A:60-80}),({A:30-40})]" 171L
}
g_peptides()  {
  run_group pep_B  "--peptides B" 1BE9 1J2X
  run_group chains_AB   "--chains [[A],[B]]" 1BE9 1COS
  run_group chains_AC_B "--chains [[A,C],[B]]" 1COS
  run_group chains_A_BC "--chains [[A],[B,C]]" 1COS
}
g_large()     {
  for id in 6NDH 7SBR 7UWK 8D6Q 7A93 5TAT; do
    local t0=$(date +%s)
    run_group large ""  "$id"
    echo "  time $id: $(( $(date +%s) - t0 )) s" | tee -a "$SUMMARY"
  done
  run_group large_dna "--dnareceptor" 5X8P 7ELH
}

# Self-consistency on files the compare runs already downloaded.
g_selfcons() {
  local d="$ROOT/selfcons"; mkdir -p "$d"
  # needs the CIFs: fetch them via the cif route of a quick compare run
  run_group selfcons_fetch "" 1BE9 1COS 5DJ6 3H9Y 1J2X 1C7K >/dev/null
  for id in 1BE9 1COS 5DJ6 3H9Y 1J2X 1C7K; do
    local l; l=$(lc "$id")
    local cif="$ROOT/selfcons_fetch/$l/cif/$l.cif"
    [ -f "$cif" ] || { echo "selfcons $id: no cif ($cif)" | tee -a "$SUMMARY"; continue; }
    local o="$d/$l"; rm -rf "$o"; mkdir -p "$o"/{plain,norm,auth,gz,stdin}
    # 1. normalization neutrality (plain only works without upper-case ions)
    $PY -m plip.plipcmd -f "$cif" -x -o "$o/plain" >"$o/plain.log" 2>&1
    $PY -m plip.plipcmd -f "$cif" --cif-normalize -x -o "$o/norm" >"$o/norm.log" 2>&1
    # 2. author-id neutrality
    $PY -m plip.plipcmd -f "$cif" --cif-normalize --cif-author-ids -x -o "$o/auth" >"$o/auth.log" 2>&1
    # 3. gzip and stdin parity
    gzip -kc "$cif" > "$o/$l.cif.gz"
    $PY -m plip.plipcmd -f "$o/$l.cif.gz" --cif-normalize --cif-author-ids -x -o "$o/gz" >"$o/gz.log" 2>&1
    cat "$cif" | $PY -m plip.plipcmd -f - --cif-normalize --cif-author-ids -x -o "$o/stdin" >"$o/stdin.log" 2>&1
    for pair in "plain norm" "norm auth" "auth gz" "auth stdin"; do
      set -- $pair
      if ls "$o/$1"/*_report.xml >/dev/null 2>&1 && ls "$o/$2"/*_report.xml >/dev/null 2>&1; then
        $PY "$TOOLS/triage_routes.py" "$o/$1" "$o/$2" > "$o/$1_vs_$2.txt" 2>&1
        echo "selfcons $id $1 vs $2: exit=$? (LABEL-only expected for plain/norm vs auth)" | tee -a "$SUMMARY"
      else
        echo "selfcons $id $1 vs $2: skipped (a run produced no report, see $o/*.log)" | tee -a "$SUMMARY"
      fi
    done
    grep -h "source_file" "$o/gz"/*_report.xml "$o/stdin"/*_report.xml 2>/dev/null \
      | sed "s/^/selfcons $id /" | tee -a "$SUMMARY"   # temp-path leak check
  done
}

g_negative()  {
  expect_refusal neg_multimodel   "" 1D9M 1ARK 2KOD
  expect_refusal neg_gt26_asyms   "" 1F52 1MNF 6J40
  expect_refusal neg_multichar    "" 6TMQ 7BGX 7KV4 8A3K 5TCU 6VZJ
  expect_refusal neg_nohydro      "--nohydro" 1BE9
  expect_refusal neg_keepmod      "--keepmod" 1BE9
  expect_refusal neg_altlocation  "--altlocation" 1BE9
  expect_refusal neg_unknown_chain "--chains [[A],[Q]]" 1BE9
  expect_refusal neg_region_typo  "--regions ({Q:1-20})" 1BE9
  expect_refusal neg_intra_none   "--intra Q" 1BE9
}

GROUPS_ALL="pdbregress baseline composite breakcomp singlerow dna rna altloc inscode hetstd intra regions peptides large selfcons negative"
for g in ${@:-$GROUPS_ALL}; do "g_$g"; done

echo; echo "== summary ($SUMMARY)"; cat "$SUMMARY"

