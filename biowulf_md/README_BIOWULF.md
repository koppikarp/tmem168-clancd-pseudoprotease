# TMEM168 Explicit-Solvent AMBER GPU MD on NIH Biowulf (3.0 us Total)

This directory contains everything needed to run **250 ns x 3 independent replicates** across all four TMEM168 Clan CD + C-clasp variants (**WT**, **p.Arg539Gln**, **p.Pro582Leu**, and **p.Thr497Met**; 12 trajectories = 3.0 us total) on the NIH Biowulf cluster using `pmemd.cuda`.

All four starting structures (`structures/tmem168_*.pdb`) were generated from the identical wild-type AFDB structure (`TMEM168_Q9H0V1_full.pdb`, residues 420-638 and 678-697) with zero AlphaFold 3 mutant coordinate bias.

## 1. Upload to Biowulf `/data/$USER`
Do **not** run AMBER MD inside `/home` (quota is small). Copy `biowulf_md/` to `/data/$USER/tmem168_md`:

```bash
scp -r biowulf_md $USER@biowulf.nih.gov:/data/$USER/tmem168_md
```

Then SSH to Biowulf and enter the directory:
```bash
ssh $USER@biowulf.nih.gov
cd /data/$USER/tmem168_md
```

## 2. Check Available GPUs
```bash
freen
```
Check free counts for `a100`, `l40s`, or `v100x` in the `gpu` partition. The scripts default to `gpu:a100:1`, which runs ~400-900 ns/day for this ~45,000-atom system (one 250 ns replicate completes in ~7-15 hours). If `a100` nodes are queued, swap `a100` to `l40s` or `v100x` in `run_biowulf_array.sbatch`.

## 3. Build AMBER Topologies (Interactive CPU Session)
Request a small interactive CPU node and run `00_prep_systems.sh`:

```bash
sinteractive --cpus-per-task=4 --mem=16g --time=01:00:00
module load amber/26   # or: module load amber
bash 00_prep_systems.sh
exit
```

This creates `systems/<VAR>/{solv.prmtop, solv.inpcrd, complex.prmtop, receptor.prmtop, ligand.prmtop}` for all four variants under `ff14SB` + `TIP3P` + 150 mM NaCl with `mbondi3` radii.

## 4. Optional Interactive Single-GPU Test
If you want to verify `pmemd.cuda` interactively before submitting the 12-job array:

```bash
sinteractive --gres=gpu:a100:1,lscratch:50 --cpus-per-task=8 --mem=32g --time=02:00:00
module load amber/26
export CUDA_VISIBLE_DEVICES=0
mkdir -p /lscratch/$SLURM_JOB_ID && cd /lscratch/$SLURM_JOB_ID
cp /data/$USER/tmem168_md/systems/WT/solv.* /data/$USER/tmem168_md/inputs/*.in .
pmemd.cuda -O -i 00_min.in -o min1.out -p solv.prmtop -c solv.inpcrd -r min1.rst7 -ref solv.inpcrd
pmemd.cuda -O -i 00b_min_unrest.in -o min2.out -p solv.prmtop -c min1.rst7 -r min2.rst7 -ref solv.inpcrd
pmemd.cuda -O -i 01_heat.in -o heat.out -p solv.prmtop -c min2.rst7 -r heat.rst7 -x heat.nc -ref solv.inpcrd
pmemd.cuda -O -i 02a_equil_density.in -o equil_dens.out -p solv.prmtop -c heat.rst7 -r equil_dens.rst7 -x equil_dens.nc -ref solv.inpcrd
pmemd.cuda -O -i 02_equil.in -o equil.out -p solv.prmtop -c equil_dens.rst7 -r equil.rst7 -x equil.nc -ref solv.inpcrd
exit
```

## 5. Submit All 12 Production Runs (250 ns x 3 Replicates x 4 Variants)
From `/data/$USER/tmem168_md`:

```bash
mkdir -p logs
sbatch run_biowulf_array.sbatch
```

Monitor progress:
```bash
squeue -u $USER
```

Each task runs:
1. `00_min.in` + `00b_min_unrest.in` (7,500 steps minimization)
2. `01_heat.in` (200 ps NVT heating, 0 K -> 310 K)
3. `02a_equil_density.in` + `02_equil.in` (2.5 ns NPT equilibration, 310 K, 1 bar)
4. `03_prod.in` (250 ns NPT production, 50 ps/frame = 5,000 frames per replicate)

## 6. Analyze Trajectories and Package Compact Results
Once all 12 array tasks finish:

```bash
sbatch analyze_biowulf.sbatch
```

This runs `cpptraj` and `MMPBSA.py` (`igb=8`, 50-250 ns window) across all 12 trajectories and generates:
- `tmem168_biowulf_md_results.tar.gz` (compact archive of all `.dat` traces, `mmpbsa_FINAL_RESULTS.dat`, `mmpbsa_per_frame.csv`, and the JSON summary; excludes multi-GB `.nc` trajectories)
- `results/tmem168_biowulf_md_summary.json` (single self-contained JSON summary)

Download `tmem168_biowulf_md_results.tar.gz` (or `results/tmem168_biowulf_md_summary.json`) back to your Mac and share it to update the preprint and Figure 4b:

```bash
scp $USER@biowulf.nih.gov:/data/$USER/tmem168_md/tmem168_biowulf_md_results.tar.gz .
```
