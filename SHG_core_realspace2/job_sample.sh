#!/bin/bash
#SBATCH --job-name=core-shg
#SBATCH --nodes=1
#SBATCH --ntasks=64
#SBATCH --cpus-per-task=1
#SBATCH --constraint=cpu
#SBATCH --qos=regular
#SBATCH --time=06:30:00
#SBATCH --output=slurm-%j.out

set -eo pipefail
start=$(date +%s)
finish() {
    rc=$?
    trap - EXIT
    printf 'End %s | elapsed %s s | exit status %d\n' "$(date -Is)" "$(( $(date +%s) - start ))" "$rc"
    exit "$rc"
}
trap finish EXIT
trap 'exit 143' TERM
trap 'exit 130' INT
trap 'exit 129' HUP
trap 'echo "Failed at line $LINENO" >&2' ERR
fail() { echo "ERROR: $*" >&2; exit 1; }
printf 'Start %s | submission directory %s\n' "$(date -Is)" "${SLURM_SUBMIT_DIR:-unset}"
[[ ${SLURM_SUBMIT_DIR:-} == /* && -d $SLURM_SUBMIT_DIR && -w $SLURM_SUBMIT_DIR ]] ||
    fail "SLURM_SUBMIT_DIR must be an absolute, writable directory"
cd -P -- "$SLURM_SUBMIT_DIR" || fail "Cannot enter submission directory"
echo "Production directory $PWD"
[[ $# == 0 ]] || fail "Run prepare_shg.pl with the scan options, then sbatch job.sh"
export LC_ALL=C OMP_NUM_THREADS=1
code=${SHG_CODE:-$HOME/Perlmutter/OCEAN/SHG_core_realspace2}
for f in shg_stage.json shg_component photon1 runlist bse.in energy_pairs.txt \
         kmesh.ipt xmesh.ipt brange.ipt wvfcninfo enkfile con.u2.dat; do
    [[ -s $f && -r $f ]] || fail "Missing or unreadable $PWD/$f. Check staging and PREP links"
done
for x in "$code"/shg_{xc_minus,rbxc_core,y1_core,t1_contract}.x; do
    [[ -x $x ]] || fail "Missing executable $x"
done

# Check the prepared grid before launching any MPI ranks. Leave the inputs intact.
abc=$(python3 - <<'CHECK'
import json
import math
from pathlib import Path

def check(ok, detail):
    if not ok:
        raise SystemExit(f"Invalid T1 preparation: {detail}. Run prepare_shg.pl again.")

stage = json.loads(Path("shg_stage.json").read_text())
grid = stage.get("target_energy_ev")
check(grid and stage.get("edge_energy_ev"), "missing --edge-energy or --energy-range")
abc = "".join(Path("shg_component").read_text().split())
check(len(abc) == 3 and set(abc) <= set("xyz") and list(abc) == stage["component"],
      "component mismatch")
runs = Path("runlist").read_text().splitlines()
check(len(runs) == 2 and runs[0].strip() == "1" and runs[1].strip().endswith("XAS"),
      "expected one XAS run")
n = grid["count"]
bse = Path("bse.in").read_text().splitlines()
check(1 <= n <= 999999 and len(bse) == n+6 and bse[2].strip() == "inv"
      and bse[4].strip() == "list" and int(bse[5]) == n, "bse.in grid")
edge = stage["edge_energy_ev"]
rows = 0
with open("energy_pairs.txt") as pairs:
    for line in pairs:
        if line.startswith("#") or not line.strip():
            continue
        d, first, target, photon = map(float, line.split())
        expected = grid["min"] + rows * grid["step"]
        check(rows < n and all(math.isclose(x, y, rel_tol=1e-12, abs_tol=1e-9) for x,y in
              [(d, expected), (target, d), (first, float(bse[6+rows])),
               (first, (d-edge)/2), (photon, (d+edge)/2)]),
              f"energy pair {rows+1} disagrees with bse.in or shg_stage.json")
        rows += 1
check(rows == n, "energy count")
print(abc)
CHECK
)
a=${abc:0:1}
c=${abc:2:1}
bc=${abc:1:2}
mapfile -t grid < <(awk '!/^#/ && NF==4 {print $2, $3}' energy_pairs.txt)
n=${#grid[@]}
printf 'Component %s, %d prepared pairs\n' "$abc" "$n"
cat runlist
head -n 6 bse.in
left=.
if [[ $a != "$c" ]]; then
    left=${SHG_LEFT_DIR:?Set SHG_LEFT_DIR to a matching dipole calculation}
    [[ -s $left/shg_xc_minus_core_$a.info && -s $left/shg_cache_d_core_$a.bin ]] || fail "Missing left dipole"
fi
module load cudatoolkit/12.4
set -u
run=(srun -n "${SLURM_NTASKS:?}")
xc=shg_xc_minus_core_$c.info
rb=shg_rbxc_core_$bc.info
"${run[@]}" "$code/shg_xc_minus.x" > OUT
grep -Fx 'status XC_MINUS_COMPLETE' "$xc"
"${run[@]}" "$code/shg_rbxc_core.x" "$xc" > OUT2
grep -Fx 'status RBXC_COMPLETE' "$rb"
# Check every vector against the requested source energy before pairing it.
awk 'NR==FNR {if ($0 !~ /^#/ && NF==4) e[++n]=$2; next}
     $1=="RbXc" {i++; if ($4!=i || ($6-e[i])^2>1e-12) exit 1; print $NF}
     END {if (i!=n) exit 1}' energy_pairs.txt "$rb" > rbxc_files.txt
mapfile -t vectors < rbxc_files.txt
: > T1.partial
for ((i=1; i<=n; i++)); do
    read -r src target <<< "${grid[i-1]}"
    vec=${vectors[i-1]}
    [[ -s $vec ]] || fail "Missing $vec"
    printf 'Point %d/%d, source %s eV, target %s eV\n' "$i" "$n" "$src" "$target"
    printf -v y 'shg_cache_Y1_core_%s_%06d.bin' "$bc" "$i"
    "${run[@]}" "$code/shg_y1_core.x" "$rb" "$vec" "$target" "$y" > "OUT2_$i"
    grep -Fx 'status Y1_COMPLETE' "$y.info"
    "$code/shg_t1_contract.x" "$left/shg_xc_minus_core_$a.info" "$left/shg_cache_d_core_$a.bin" \
        "$y.info" "$y" "E_$i.out"
    awk -v t="$target" -v k="$i" '
        $1=="status" {ok=($2=="T1_COMPLETE")}
        $1=="source_index" {idx=$2}
        $1=="target_energy_ev" {v=$2}
        $1=="T1_real" {r=$2}
        $1=="T1_imag" {im=$2}
        $1=="T1_abs" {m=$2}
        END {if (!ok || idx!=k || v=="" || (v-t)^2>1e-12 || r=="" || im=="" || m=="") exit 1
             print t,r,im,m}' "E_$i.out" >> T1.partial
done
mv T1.partial T1.txt
echo "Raw T1 table $PWD/T1.txt"
