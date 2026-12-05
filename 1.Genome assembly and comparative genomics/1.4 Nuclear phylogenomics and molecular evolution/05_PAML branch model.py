#!/usr/bin/env python3

import re
import subprocess
from pathlib import Path
from multiprocessing import Pool

import pandas as pd
from scipy.stats import chi2

# Run from the 1.4 Nuclear phylogenomics and molecular evolution directory.
WORK_DIR = Path('PAML_Runs')
TREE_SRC_DIR = Path('GeneTrees')
THREADS = 16
OUTPUT_CSV = WORK_DIR / 'BranchModel_Standard_Results.csv'

# Original codon-model settings shared by both branch models.
BASE_CTL = '''
noisy = 0
verbose = 0
runmode = 0
seqtype = 1
CodonFreq = 2
NSsites = 0
icode = 0
fix_kappa = 0
kappa = 2
fix_omega = 0
omega = 0.5
fix_alpha = 1
alpha = 0
cleandata = 1
'''


def prepare_labeled_tree(tree_src, tree_dst):
    """Remove support labels and label the two G4 terminal branches."""
    tree = tree_src.read_text().strip()
    if tree.count(';') != 1 or not tree.endswith(';'):
        return False

    # Remove numeric or SH-aLRT/UFBoot internal node support labels.
    tree = re.sub(r'\)(\d+(?:\.\d+)?)(?:/\d+(?:\.\d+)?)?(?=\s*[:,);])', ')', tree)

    # Match terminal gene IDs only, not internal branches.
    for marker, label in [('Xa_m', 1), ('Xa_g', 2)]:
        pattern = r'([,(]\s*)([^,():;\s]*' + marker + r'[^,():;\s]*)(?=\s*[:,)])'
        tree, count = re.subn(pattern, rf'\g<1>\g<2> #{label}', tree)
        if count != 1:
            return False

    tree_dst.write_text(tree + '\n')
    return True


def read_mlc(path):
    """Read log likelihood and branch-class omega estimates."""
    if not path.is_file():
        return None, []
    text = path.read_text()
    number = r'[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][-+]?\d+)?'
    lnl = re.search(r'lnL\(ntime:[^\n]*?\):\s*(' + number + r')', text)
    omega = re.search(r'w ratios:[ \t]*([^\r\n]+)', text)
    values = [float(x) for x in re.findall(number, omega.group(1))] if omega else []
    return float(lnl.group(1)) if lnl else None, values


def run_paml_for_gene(gene):
    gene_dir = WORK_DIR / gene
    phy_file = gene_dir / f'{gene}.phy'
    tree_src = TREE_SRC_DIR / f'{gene}.treefile'
    tree_labeled = gene_dir / 'labeled.nwk'

    if not tree_src.is_file():
        return {'Gene': gene, 'Error': 'Missing gene tree'}
    if not prepare_labeled_tree(tree_src, tree_labeled):
        return {'Gene': gene, 'Error': 'Tree labeling failed'}

    # M0: one ratio; M1 (file name): three ratios, CODEML model = 2.
    for name, model in [('M0', 0), ('M1', 2)]:
        ctl = gene_dir / f'{name}.ctl'
        mlc = gene_dir / f'{name}.mlc'
        ctl.write_text(
            f'seqfile = {phy_file.name}\n'
            f'treefile = {tree_labeled.name}\n'
            f'outfile = {mlc.name}\n'
            f'{BASE_CTL}\nmodel = {model}\n'
        )
        # Remove stale output before rerunning a model.
        if mlc.exists():
            mlc.unlink()
        with (gene_dir / f'{name}.log').open('w') as log:
            run = subprocess.run(['codeml', ctl.name], cwd=gene_dir,
                                 stdout=log, stderr=subprocess.STDOUT)
        if run.returncode != 0:
            return {'Gene': gene, 'Error': f'{name} failed; see {name}.log'}

    lnl_m0, _ = read_mlc(gene_dir / 'M0.mlc')
    lnl_m1, omega = read_mlc(gene_dir / 'M1.mlc')
    if lnl_m0 is None or lnl_m1 is None or len(omega) != 3:
        return {'Gene': gene, 'Error': 'Missing likelihood or three omega estimates'}

    # Preserve the original LRT (two additional free parameters).
    lrt_stat = max(0, 2 * (lnl_m1 - lnl_m0))
    return {
        'Gene': gene,
        'lnL_M0': lnl_m0,
        'lnL_M1': lnl_m1,
        'P_value': chi2.sf(lrt_stat, df=2),
        'w_bg': omega[0],
        'w_Xam': omega[1],
        'w_Xag': omega[2],
        'Error': 'None'
    }


if __name__ == '__main__':
    genes = sorted(d.name for d in WORK_DIR.iterdir()
                   if d.is_dir() and (d / f'{d.name}.phy').is_file())
    if not genes:
        raise SystemExit('No codon alignments found in PAML_Runs/')

    with Pool(THREADS) as pool:
        results = pool.map(run_paml_for_gene, genes)

    columns = ['Gene', 'lnL_M0', 'lnL_M1', 'P_value', 'w_bg', 'w_Xam', 'w_Xag', 'Error']
    df = pd.DataFrame(results, columns=columns)
    df.to_csv(OUTPUT_CSV, index=False)
    print(f'Completed {len(df)} genes; successful fits: {(df["Error"] == "None").sum()}')
