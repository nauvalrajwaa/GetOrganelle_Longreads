#!/usr/bin/env python3
import os
import sys
import subprocess
from argparse import ArgumentParser

PATH_OF_THIS_SCRIPT = os.path.split(os.path.realpath(__file__))[0]
REPO_ROOT = os.path.realpath(os.path.join(PATH_OF_THIS_SCRIPT))


def run(cmd, capture=False):
    print("RUN:", " ".join(cmd))
    if capture:
        return subprocess.check_output(cmd, stderr=subprocess.STDOUT).decode()
    else:
        subprocess.check_call(cmd)


def find_tab_in_dir(d):
    for fname in os.listdir(d):
        if fname.endswith('.tab') or fname.endswith('.csv'):
            return os.path.join(d, fname)
    return None


def main():
    parser = ArgumentParser(description="Build graph (from GFA/FASTG/FASTA) and run disentangling pipeline")
    parser.add_argument("-i", dest="input", required=True, help="Input graph or fasta file (.gfa/.fastg/.fasta/.fa)")
    parser.add_argument("-F", dest="mode", required=True,
                        help="Target organelle type: embplant_pt/embplant_mt/embplant_nr/other_pt/animal_mt/fungus_mt/fungus_nr")
    parser.add_argument("-o", dest="out_dir", required=True, help="Output directory")
    parser.add_argument("-L", dest="overlap", type=int, default=55,
                        help="Overlap (kmer) when reconstructing graph from fasta (default: 55)")
    parser.add_argument("-t", dest="threads", type=int, default=4, help="Threads for BLAST in slim_graph")
    parser.add_argument("--keep-temp", dest="keep_temp", action="store_true", default=False,
                        help="Keep intermediate files")
    args = parser.parse_args()

    inp = os.path.realpath(args.input)
    out_dir = os.path.realpath(args.out_dir)
    os.makedirs(out_dir, exist_ok=True)

    # step 1: if fasta, reconstruct graph to fastg
    fastg_path = inp
    tmp_fastg = os.path.join(out_dir, 'input.reconstructed.fastg')
    if inp.lower().endswith(('.fa', '.fasta', '.fna')):
        cmd = [sys.executable, os.path.join(PATH_OF_THIS_SCRIPT, 'Utilities', 'reconstruct_graph_from_fasta.py'),
               '-i', inp, '-o', tmp_fastg, '-L', str(args.overlap)]
        run(cmd)
        fastg_path = tmp_fastg

    # step 2: run slim_graph.py to label contigs and produce a tab file
    # use out_dir and a prefix so outputs are predictable
    prefix = 'built'
    slim_cmd = [sys.executable, os.path.join(PATH_OF_THIS_SCRIPT, 'Utilities', 'slim_graph.py'),
                fastg_path, '-F', args.mode, '--out-dir', out_dir, '--prefix', prefix,
                '--threads', str(args.threads)]
    run(slim_cmd)

    tab_file = find_tab_in_dir(out_dir)
    if not tab_file:
        # try input dir
        tab_file = find_tab_in_dir(os.path.dirname(fastg_path))
    if not tab_file:
        print("Error: could not find labeled tab file produced by slim_graph in", out_dir)
        sys.exit(2)

    # step 3: run disentangle_organelle_assembly.py
    disentangle_cmd = [sys.executable, os.path.join(PATH_OF_THIS_SCRIPT, 'Utilities', 'disentangle_organelle_assembly.py'),
                       '-g', fastg_path, '-t', tab_file, '-o', out_dir, '-F', args.mode,
                       '--prefix', 'result', '--time-limit', '1800']
    if args.keep_temp:
        disentangle_cmd.append('--keep-temp')
    run(disentangle_cmd)

    print("Done. Results (if any) are in:", out_dir)


if __name__ == '__main__':
    main()
