#!/usr/bin/env bash
set -e # Stop jika ada error

# ==========================================
# SIMPLE INSTALLER SCRIPT
# ==========================================
# Pastikan Anda sudah berada di environment: getorganelle_longreads
# Cek sederhana saja:
if [[ "$CONDA_DEFAULT_ENV" != "getorganelle_longreads" ]]; then
    echo "ERROR: Anda SALAH KAMAR."
    echo "Mohon ketik: conda activate getorganelle_longreads"
    exit 1
fi

CURRENT_DIR="$( cd "$( dirname "${BASH_SOURCE[0]}" )" && pwd )"

echo "=== Mulai Instalasi Bertahap ==="

# TAHAP 1: Core Libraries (Dari conda-forge)
echo "[1/3] Install Library Python (Numpy, Matplotlib, dll)..."
conda install -y -c conda-forge \
    numpy \
    pandas \
    matplotlib \
    scipy \
    sympy \
    requests \
    psutil \
    biopython

# TAHAP 2: Tools Bioinformatika (Dari bioconda)
echo "[2/3] Install Tools (Flye, Spades, Blast, dll)..."
# Kita pisah biar tidak berat
conda install -y -c bioconda -c conda-forge spades flye canu raven-assembler minimap2
conda install -y -c bioconda -c conda-forge bowtie2 blast perl pigz bandage

# TAHAP 3: GetOrganelle
echo "[3/3] Install Script GetOrganelle..."
cd "$CURRENT_DIR"
pip install --no-deps .

echo "=== SELESAI! ==="
echo "Cek instalasi dengan perintah: get_organelle_from_reads.py --check-dependency"