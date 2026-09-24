#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 2 ]]; then
  echo "Usage: $0 INPUT.mol RUN_DIR" >&2
  exit 64
fi

input_mol="$(realpath "$1")"
run_dir="$(realpath -m "$2")"
bossdir="${BOSSdir:?Set BOSSdir to the local BOSS 5.1 installation}"
autozmat="${BOSS_AUTOZMAT:-$bossdir/autozmat}"
boss="${BOSS_EXE:-$bossdir/BOSS}"
typeqlj="${BOSS_TYPEQLJ:-$bossdir/miscexec/typeQLJ}"
nb_cutoff="${BOSS_NB_CUTOFF:-100.0000}"
zmat_option="${BOSS_ZMAT_OPTION:-default}"
zmat_format="${BOSS_ZMAT_FORMAT:-boss}"
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

mkdir -p "$run_dir"
cd "$run_dir"

printf '%q ' "$autozmat" -i mdl -o "$zmat_format" -z "$zmat_option" -p "$bossdir/oplsaa.par" -f ZMAT.untyped -e autozmat.stderr "$input_mol" > autozmat.command
printf '\n' >> autozmat.command
set +e
"$autozmat" -i mdl -o "$zmat_format" -z "$zmat_option" -p "$bossdir/oplsaa.par" -f ZMAT.untyped -e autozmat.stderr "$input_mol" > autozmat.stdout 2>&1
autozmat_rc=$?
set -e
printf '%s\n' "$autozmat_rc" > autozmat.returncode
[[ $autozmat_rc -eq 0 ]]

python "$script_dir/filter_zmat_variable_torsions.py" \
  ZMAT.untyped \
  --audit variable_torsion_filter_audit.json

"$autozmat" -i boss -o pdb -x -f zmat_order.pdb -e zmat_to_pdb.stderr ZMAT.untyped > zmat_to_pdb.stdout 2>&1
printf '%s\nN\n' "zmat_order.pdb" > typeqlj.stdin
set +e
"$typeqlj" < typeqlj.stdin > typeqlj.stdout 2> typeqlj.stderr
typeqlj_rc=$?
set -e
printf '%s\n' "$typeqlj_rc" > typeqlj.returncode
[[ $typeqlj_rc -eq 0 ]]
mv typ.out typeqlj.out

python "$script_dir/build_typed_zmat.py" \
  --raw-zmat ZMAT.untyped \
  --typeqlj typeqlj.out \
  --output ZMAT \
  --audit typed_zmat_audit.json

cp ZMAT optzmat
cp "$bossdir/scripts/OPLMpar" boss_classical_fullm.par
sed -i -E "s/^([[:space:]]*0\.0000[[:space:]]+0\.0000)[[:space:]]+100\.0000$/\1  ${nb_cutoff}/" boss_classical_fullm.par
cat boss_classical_fullm.par "$bossdir/oplsaa.par" > boss_parameter_stream.par

export INFILE=optin
export UPFILE=optup
export SAVE=svopt
export AVERAGE=optav
export ZMATRIX=optzmat
export SLVZMAT=slvzmat
export PARAMETER=boss_parameter_stream.par
export BANGPAR="$bossdir/oplsaa.sb"
export WATERBOX="$bossdir/watbox"
export ORG1BOX="$bossdir/org1box"
export ORG2BOX="$bossdir/org2box"
export SUMMARY=sum
export OUTPUT=out
export PLTFILE=plt.pdb

{
  printf 'BOSSdir=%s\n' "$bossdir"
  printf 'BOSS_AUTOZMAT=%s\n' "$autozmat"
  printf 'BOSS_TYPEQLJ=%s\n' "$typeqlj"
  printf 'BOSS_EXE=%s\n' "$boss"
  printf 'BOSS_NB_CUTOFF=%s\n' "$nb_cutoff"
  printf 'BANGPAR=%s\n' "$BANGPAR"
  printf 'PARAMETER=%s\n' "$PARAMETER"
  printf 'ZMATRIX=%s\n' "$ZMATRIX"
  printf 'OUTPUT=%s\n' "$OUTPUT"
  printf 'SUMMARY=%s\n' "$SUMMARY"
  printf 'PLTFILE=%s\n' "$PLTFILE"
} > boss.environment
printf '%q 711 000000 0.000 0.000 0.000\n' "$boss" > boss.command
set +e
"$boss" 711 000000 0.000 0.000 0.000 > boss.stdout 2> boss.stderr
boss_rc=$?
set -e
printf '%s\n' "$boss_rc" > boss.returncode
exit "$boss_rc"
