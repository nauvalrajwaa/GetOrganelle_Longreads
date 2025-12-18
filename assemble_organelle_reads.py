#!/usr/bin/env python
import argparse
import sys
import os
import shutil
import random
import logging
from math import inf
import subprocess
import GetOrganelleLib
from GetOrganelleLib.seq_parser import *
from GetOrganelleLib.pipe_control_func import *

# Copied constants
PATH_OF_THIS_SCRIPT = os.path.split(os.path.realpath(__file__))[0]
GO_LIB_PATH = os.path.split(GetOrganelleLib.__file__)[0]
SYSTEM_NAME = "linux" if sys.platform.startswith("linux") else "macOS"
GO_DEP_PATH = os.path.realpath(os.path.join(GO_LIB_PATH, "..", "GetOrganelleDep", SYSTEM_NAME))
UTILITY_PATH = os.path.join(PATH_OF_THIS_SCRIPT, "Utilities")
LBL_DB_PATH = os.path.join(GO_LIB_PATH, "LabelDatabase")
SEQ_DB_PATH = os.path.join(GO_LIB_PATH, "SeedDatabase")

# Copied functions
def making_seed_reads_using_mapping(seed_file, original_fq_files,
                                    out_base, resume, verbose_log, threads, random_seed, organelle_type, prefix,
                                    keep_temp, bowtie2_other_options, minimap2_other_options, log_handler, which_bowtie2="", assembler=None):
    seed_dir = os.path.join(out_base, prefix + "seed")
    if not os.path.exists(seed_dir):
        os.mkdir(seed_dir)
    bowtie_out_base = os.path.join(seed_dir, prefix + organelle_type + ".initial")
    total_seed_fq = bowtie_out_base + ".fq"
    total_seed_sam = bowtie_out_base + ".sam"
    seed_index_base = seed_file + '.index'
    map_with_bowtie2(seed_file=seed_file, original_fq_files=original_fq_files,
                     bowtie_out=bowtie_out_base, resume=resume, threads=threads, random_seed=random_seed,
                     generate_fq=True, target_echo_name="seed", log_handler=log_handler, verbose_log=verbose_log,
                     which_bowtie2=which_bowtie2, bowtie2_mode="", bowtie2_other_options=bowtie2_other_options,
                     minimap2_other_options=minimap2_other_options, assembler=assembler)
    if not keep_temp:
        for seed_index_file in [x for x in os.listdir(seed_dir) if x.startswith(os.path.basename(seed_index_base))]:
            os.remove(os.path.join(seed_dir, seed_index_file))
    if not os.path.exists(total_seed_fq) or os.path.getsize(total_seed_fq) == 0:
         log_handler.error("No seed reads found!")
         sys.exit(1)
    seed_fq_size = os.path.getsize(total_seed_fq)
    log_handler.info("Seed reads made: " + total_seed_fq + " (" + str(int(seed_fq_size)) + " bytes)")
    return total_seed_fq, total_seed_sam, seed_file

def assembly_with_flye(spades_kmer, flye_out_put, parameters, out_base, prefix, original_fq_files, reads_paired,
                       which_flye, verbose_log, resume, threads, log_handler, reconstruct_overlap=55, genome_size="200k"):
    # choose reads: prefer unpaired/first FASTQ in original_fq_files or extended files if exist
    read_inputs = []
    # if extended single files exist, use them
    for i in range(len(original_fq_files)):
        candidate = os.path.join(out_base, prefix + "extended_" + str(i + 1) + ".fq")
        if os.path.exists(candidate) and os.path.getsize(candidate) > 0:
            read_inputs.append(candidate)
    # fallback to original_fq_files
    if not read_inputs:
        for f in original_fq_files:
            if os.path.exists(f) and os.path.getsize(f) > 0:
                read_inputs.append(f)
    if not read_inputs:
        log_handler.error("No reads found for Flye assembly!")
        return False

    if resume and os.path.exists(flye_out_put):
        if verbose_log:
            log_handler.info("Flye output existed, skipping assembly.")
        return True

    # build command: use --nano-raw for ONT; user must ensure reads are raw ONT
    reads_arg = ",".join(read_inputs)
    flye_bin = os.path.join(which_flye, "flye") if which_flye else "flye"
    # Added --meta based on some usage patterns but standard flye usually takes --nano-raw or --pacbio-raw
    # For now we stick to --nano-raw as per main script
    flye_cmd = [flye_bin, "--nano-raw", reads_arg, "--out-dir", flye_out_put, "--threads", str(threads), "--genome-size", str(genome_size)]
    if verbose_log:
        log_handler.info("Running Flye: " + " ".join(flye_cmd))
    try:
        proc = subprocess.Popen(" ".join(flye_cmd), stdout=subprocess.PIPE, stderr=subprocess.STDOUT, shell=True)
        out, err = proc.communicate()
        outstr = out.decode("utf8") if out else ""
        if "error" in outstr.lower():
            log_handler.error(outstr)
            return False
    except Exception as e:
        log_handler.error(str(e))
        return False

    if os.path.exists(flye_out_put):
        # convert Flye contigs to assembly_graph.fastg
        contig_candidates = [os.path.join(flye_out_put, 'assembly.fasta'),
                             os.path.join(flye_out_put, 'assembly.fa'),
                             os.path.join(flye_out_put, 'contigs.fasta'),
                             os.path.join(flye_out_put, 'contigs.fa')]
        contig_file = None
        for c in contig_candidates:
            if os.path.exists(c):
                contig_file = c
                break
        if contig_file:
            kdir = os.path.join(flye_out_put, 'K0')
            try:
                os.makedirs(kdir, exist_ok=True)
                recon_cmd = [sys.executable, os.path.join(UTILITY_PATH, 'reconstruct_graph_from_fasta.py'),
                             '-i', contig_file, '-o', os.path.join(kdir, 'assembly_graph.fastg'), '-L', str(reconstruct_overlap)]
                if verbose_log:
                    log_handler.info('Running: ' + ' '.join(recon_cmd))
                subprocess.check_call(recon_cmd)
                log_handler.info("Flye assembling finished and contigs converted to assembly_graph.fastg.")
                return True
            except Exception as e:
                log_handler.error("Flye assembled but converting contigs to graph failed: %s" % str(e))
                return False
        else:
            log_handler.info("Flye assembling finished (no contigs found to convert).")
            return True
    else:
        log_handler.error("Flye assembling failed.")
        return False

def assembly_with_canu(spaces_kmer, canu_out_put, parameters, out_base, prefix, original_fq_files, reads_paired,
                      which_canu, verbose_log, resume, threads, log_handler, reconstruct_overlap=55, genome_size="200k"):
    read_inputs = []
    for i in range(len(original_fq_files)):
        candidate = os.path.join(out_base, prefix + "extended_" + str(i + 1) + ".fq")
        if os.path.exists(candidate) and os.path.getsize(candidate) > 0:
            read_inputs.append(candidate)
    if not read_inputs:
        for f in original_fq_files:
            if os.path.exists(f) and os.path.getsize(f) > 0:
                read_inputs.append(f)
    if not read_inputs:
        log_handler.error("No reads found for Canu assembly!")
        return False
    if resume and os.path.exists(canu_out_put):
        if verbose_log:
            log_handler.info("Canu output existed, skipping assembly.")
        return True
    reads_arg = ",".join(read_inputs)
    canu_bin = os.path.join(which_canu, "canu") if which_canu else "canu"
    canu_cmd = [canu_bin, "-p", "getorg", "-d", canu_out_put, "genomeSize=" + str(genome_size), "useGrid=false", "-nanopore-raw", reads_arg, "maxThreads=" + str(threads)]
    if verbose_log:
        log_handler.info("Running Canu: " + " ".join(canu_cmd))
    try:
        proc = subprocess.Popen(" ".join(canu_cmd), stdout=subprocess.PIPE, stderr=subprocess.STDOUT, shell=True)
        out, err = proc.communicate()
        outstr = out.decode("utf8") if out else ""
        if "error" in outstr.lower():
            log_handler.error(outstr)
            return False
    except Exception as e:
        log_handler.error(str(e))
        return False
    contig_file = os.path.join(canu_out_put, "getorg.contigs.fasta")
    if os.path.exists(contig_file):
        kdir = os.path.join(canu_out_put, 'K0')
        try:
            os.makedirs(kdir, exist_ok=True)
            recon_cmd = [sys.executable, os.path.join(UTILITY_PATH, 'reconstruct_graph_from_fasta.py'),
                         '-i', contig_file, '-o', os.path.join(kdir, 'assembly_graph.fastg'), '-L', str(reconstruct_overlap)]
            if verbose_log:
                log_handler.info('Running: ' + ' '.join(recon_cmd))
            subprocess.check_call(recon_cmd)
            log_handler.info("Canu assembling finished and contigs converted to assembly_graph.fastg.")
            return True
        except Exception as e:
            log_handler.error("Canu assembled but converting contigs to graph failed: %s" % str(e))
            return False
    else:
        log_handler.error("Canu assembling failed or contigs not found.")
        return False

def assembly_with_raven(spaces_kmer, raven_out_put, parameters, out_base, prefix, original_fq_files, reads_paired,
                       which_raven, verbose_log, resume, threads, log_handler, reconstruct_overlap=55):
    read_inputs = []
    for i in range(len(original_fq_files)):
        candidate = os.path.join(out_base, prefix + "extended_" + str(i + 1) + ".fq")
        if os.path.exists(candidate) and os.path.getsize(candidate) > 0:
            read_inputs.append(candidate)
    if not read_inputs:
        for f in original_fq_files:
            if os.path.exists(f) and os.path.getsize(f) > 0:
                read_inputs.append(f)
    if not read_inputs:
        log_handler.error("No reads found for Raven assembly!")
        return False
    if resume and os.path.exists(raven_out_put):
        if verbose_log:
            log_handler.info("Raven output existed, skipping assembly.")
        return True
    reads_arg = " ".join(read_inputs)
    raven_bin = os.path.join(which_raven, "raven") if which_raven else "raven"
    out_fa = os.path.join(raven_out_put, "raven_assembly.fasta")
    if not os.path.isdir(raven_out_put):
        os.makedirs(raven_out_put, exist_ok=True)
    raven_cmd = raven_bin + " -t " + str(threads) + " " + reads_arg + " > " + out_fa
    if verbose_log:
        log_handler.info("Running Raven: " + raven_cmd)
    try:
        proc = subprocess.Popen(raven_cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, shell=True)
        out, err = proc.communicate()
        outstr = out.decode("utf8") if out else ""
        if "error" in outstr.lower():
            log_handler.error(outstr)
            return False
    except Exception as e:
        log_handler.error(str(e))
        return False
    if os.path.exists(out_fa):
        kdir = os.path.join(raven_out_put, 'K0')
        try:
            os.makedirs(kdir, exist_ok=True)
            recon_cmd = [sys.executable, os.path.join(UTILITY_PATH, 'reconstruct_graph_from_fasta.py'),
                         '-i', out_fa, '-o', os.path.join(kdir, 'assembly_graph.fastg'), '-L', str(reconstruct_overlap)]
            if verbose_log:
                log_handler.info('Running: ' + ' '.join(recon_cmd))
            subprocess.check_call(recon_cmd)
            log_handler.info("Raven assembling finished and contigs converted to assembly_graph.fastg.")
            return True
        except Exception as e:
            log_handler.error("Raven assembled but converting contigs to graph failed: %s" % str(e))
            return False
    else:
        log_handler.error("Raven assembling failed.")
        return False

def main():
    parser = argparse.ArgumentParser(description="Assemble organelle (Read Recruitment + Assembly Only)")
    parser.add_argument("-u", dest="unpaired_fq_files", required=True, help="Input file(s) with unpaired (long) reads.")
    parser.add_argument("-o", dest="output_base", required=True, help="Output directory.")
    parser.add_argument("-s", dest="seed_file", help="Input fasta format file as initial seed (optional, default: db).")
    parser.add_argument("-F", dest="organelle_type", required=True, help="Target organelle type (embplant_pt, etc).")
    parser.add_argument("-t", dest="threads", type=int, default=1, help="Threads.")
    parser.add_argument("--assembler", dest="assembler", default="flye", help="Assembler: flye, canu, raven.")
    parser.add_argument("--which-bowtie2", dest="which_bowtie2", default="", help="Path to bowtie2 or minimap2.")
    parser.add_argument("--bowtie2-options", dest="bowtie2_options", default="", help="Bowtie2 options.")
    parser.add_argument("--minimap2-options", dest="minimap2_options", default="", help="Minimap2 options.")
    parser.add_argument("--which-flye", dest="which_flye", default="", help="Path to Flye.")
    parser.add_argument("--which-canu", dest="which_canu", default="", help="Path to Canu.")
    parser.add_argument("--which-raven", dest="which_raven", default="", help="Path to Raven.")
    parser.add_argument("--keep-temp", dest="keep_temp_files", action="store_true", default=False, help="Keep temp files.")
    parser.add_argument("--overwrite", dest="script_overwrite", action="store_true", default=False, help="Overwrite output.")
    parser.add_argument("--continue", dest="script_resume", action="store_true", default=False, help="Resume.")
    parser.add_argument("--verbose", dest="verbose_log", action="store_true", default=False, help="Verbose output.")
    
    # Ignored arguments (kept for compatibility so user commands don't break)
    parser.add_argument("-w", dest="word_size", help="Ignored (extension skipped).")
    parser.add_argument("-R", dest="max_rounds", help="Ignored (extension skipped).")
    parser.add_argument("--reduce-reads-for-coverage", dest="reduce_reads", help="Ignored (using all recruited reads).")
    parser.add_argument("--max-n-words", dest="max_n_words", help="Ignored.")
    parser.add_argument("--max-extending-len", dest="max_extending_len", help="Ignored.")
    parser.add_argument("--disentangle-time-limit", dest="disentangle_time_limit", help="Ignored (use in build_from_graph).")
    parser.add_argument("--expected-max-size", dest="expected_max_size", help="Ignored (use in build_from_graph).")
    parser.add_argument("--expected-min-size", dest="expected_min_size", help="Ignored (use in build_from_graph).")
    parser.add_argument("--reverse-lsc", dest="reverse_lsc", action="store_true", help="Ignored (use in build_from_graph).")

    args = parser.parse_args()

    # Logging setup
    if args.script_overwrite:
        if os.path.exists(args.output_base):
            shutil.rmtree(args.output_base)
        os.makedirs(args.output_base)
    elif args.script_resume:
        if not os.path.exists(args.output_base):
             os.makedirs(args.output_base)
    else:
        if os.path.exists(args.output_base):
            print("Error: Output directory exists. Use --overwrite or --continue.")
            sys.exit(1)
        os.makedirs(args.output_base)

    log_handler = simple_log(logging.getLogger(), args.output_base, "assemble_org.")
    log_handler.info("Starting Assembly-Only Pipeline...")

    # Input handling
    original_fq_files = args.unpaired_fq_files.split(",")
    # Seed handling
    if not args.seed_file:
         args.seed_file = os.path.join(SEQ_DB_PATH, args.organelle_type + ".fasta")

    # Step 1: Making Seed Reads (Recruitment)
    log_handler.info("Step 1: Recruiting reads using " + (args.which_bowtie2 if "minimap" in args.which_bowtie2 else "bowtie2") + "...")
    seed_fq, seed_sam, used_seed = making_seed_reads_using_mapping(
        seed_file=args.seed_file,
        original_fq_files=original_fq_files,
        out_base=args.output_base,
        resume=args.script_resume,
        verbose_log=args.verbose_log,
        threads=args.threads,
        random_seed=12345,
        organelle_type=args.organelle_type,
        prefix="recruited.",
        keep_temp=args.keep_temp_files,
        bowtie2_other_options=args.bowtie2_options,
        minimap2_other_options=args.minimap2_options,
        log_handler=log_handler,
        which_bowtie2=args.which_bowtie2,
        assembler=args.assembler
    )

    # Step 2: Assembly
    log_handler.info("Step 2: Assembling with " + args.assembler + "...")
    asm_out_dir = os.path.join(args.output_base, "assembly_" + args.assembler)
    
    success = False
    if args.assembler == "flye":
        success = assembly_with_flye(None, asm_out_dir, "", args.output_base, "recruited.seed." + args.organelle_type + ".initial", 
                                     original_fq_files, {'input': False, 'pair_out': False}, 
                                     args.which_flye, args.verbose_log, args.script_resume, args.threads, log_handler)
    elif args.assembler == "canu":
        success = assembly_with_canu(None, asm_out_dir, "", args.output_base, "recruited.seed." + args.organelle_type + ".initial", 
                                     original_fq_files, {'input': False, 'pair_out': False}, 
                                     args.which_canu, args.verbose_log, args.script_resume, args.threads, log_handler)
    elif args.assembler == "raven":
        success = assembly_with_raven(None, asm_out_dir, "", args.output_base, "recruited.seed." + args.organelle_type + ".initial", 
                                      original_fq_files, {'input': False, 'pair_out': False}, 
                                      args.which_raven, args.verbose_log, args.script_resume, args.threads, log_handler)
    else:
        log_handler.error("Unsupported assembler: " + args.assembler)
        sys.exit(1)

    if success:
        log_handler.info("Assembly finished successfully.")
        log_handler.info("Output Graph: " + os.path.join(asm_out_dir, "K0", "assembly_graph.fastg"))
        log_handler.info("Now you can run build_from_graph.py using this graph.")
    else:
        log_handler.error("Assembly failed.")
        sys.exit(1)

if __name__ == "__main__":
    main()
