#!/usr/bin/env bash

# Warna Output
BOLD='\033[1m'
GREEN='\033[0;32m'
RED='\033[0;31m'
NC='\033[0m' # No Color

echo -e "${BOLD}Checking GetOrganelle Long-Read Dependencies...${NC}\n"

# Header Tabel
printf "${BOLD}%-25s | %-20s | %-s${NC}\n" "TOOL NAME" "VERSION" "PATH / STATUS"
echo "---------------------------------------------------------------------------------"

# --- FUNGSI CEK PYTHON LIBS ---
check_python_lib() {
    lib_name=$1
    # Mengambil versi via python one-liner
    ver=$(python3 -c "import $lib_name; print($lib_name.__version__)" 2>/dev/null)
    
    if [ -n "$ver" ]; then
        printf "%-25s | ${GREEN}%-20s${NC} | Python Package (OK)\n" "$lib_name" "$ver"
    else
        printf "%-25s | ${RED}%-20s${NC} | Not Installed\n" "$lib_name" "MISSING"
    fi
}

# --- FUNGSI CEK BINARY TOOLS ---
check_binary() {
    tool_cmd=$1
    display_name=$2
    
    # Deteksi Path
    if command -v "$tool_cmd" >/dev/null 2>&1; then
        tool_path=$(command -v "$tool_cmd")
        
        # Deteksi Versi (Tiap tool beda cara panggil versinya)
        case "$tool_cmd" in
            "blastn")
                raw_ver=$($tool_cmd -version 2>&1 | head -n 1 | awk '{print $2}') ;;
            "perl")
                raw_ver=$(perl -e 'print $^V') ;;
            "get_organelle_from_reads.py")
                # GetOrganelle kadang tidak print version clean, kita ambil dari pip
                raw_ver=$(pip show GetOrganelle 2>/dev/null | grep Version | awk '{print $2}') ;;
            *)
                # Default: ambil output --version baris pertama, ambil angka depannya
                raw_ver=$($tool_cmd --version 2>&1 | head -n 1 | grep -oE '[0-9]+\.[0-9]+(\.[0-9]+)?([a-z0-9\-]+)?' | head -n 1) ;;
        esac

        # Jika versi kosong, tulis Unknown
        if [ -z "$raw_ver" ]; then raw_ver="Detected"; fi

        printf "%-25s | ${GREEN}%-20s${NC} | %s\n" "$display_name" "$raw_ver" "$tool_path"
    else
        printf "%-25s | ${RED}%-20s${NC} | Not found in PATH\n" "$display_name" "MISSING"
    fi
}

# 1. Cek Python Libraries
echo -e "\n--- [ Python Libraries ] ---"
check_python_lib "numpy"
check_python_lib "sympy"
check_python_lib "scipy"
check_python_lib "requests"
check_python_lib "matplotlib"
check_python_lib "Bio"  # Biopython
check_python_lib "psutil"

# 2. Cek Assemblers & Core Tools
echo -e "\n--- [ Assemblers & Tools ] ---"
# Format: check_binary "command_asli" "Nama_Tampilan"

# GetOrganelle
check_binary "get_organelle_from_reads.py" "GetOrganelle Script"

# Short Read Tools
check_binary "spades.py" "SPAdes"
check_binary "bowtie2" "Bowtie2"
check_binary "blastn" "BLAST+"
check_binary "perl" "Perl"

# Long Read Tools
check_binary "flye" "Flye"
check_binary "canu" "Canu"

# Raven kadang bernama raven atau raven-assembler
if command -v raven >/dev/null 2>&1; then
    check_binary "raven" "Raven"
else
    check_binary "raven-assembler" "Raven"
fi

check_binary "minimap2" "Minimap2"

# Optional
check_binary "pigz" "Pigz (Compression)"
check_binary "Bandage" "Bandage (Viewer)"

echo -e "\n${BOLD}Check Complete.${NC}"
