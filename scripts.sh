python3 get_organelle_from_reads.py \
  -u /data/6.PANEL_EXPERTS/wikoaw/datadrive/0.RAW/WGS/87-3/20251205_1519_1G_PBC43447_76e317f6/fastq_pass/87_3_clean.fastq \
  -o results/sackk_pt_1 \
  -t 64 \
  -F embplant_pt \
  -R 40 \
  -w 55 \
  --assembler flye \
  --which-bowtie2 minimap2 \
  --bowtie2-options "" \
  --minimap2-options "-x map-ont" \
  --which-flye /data/6.PANEL_EXPERTS/wikoaw/miniforge3/envs/getorganelle_longreads/bin/flye \
  --max-n-words 5E7 \
  --max-n-words inf \
  --max-extending-len inf \
  --disentangle-time-limit 7200 \
  --expected-max-size 150000 \
  --expected-min-size 10000 \
  --reverse-lsc \
  --overwrite \
  --verbose 2>> logs/error_sackk_pt_1.log

  ##  --overwrite \
  ##  --config-dir /data/6.PANEL_EXPERTS/wikoaw/Nauval/GetOrganelle_Longreads/GetOrganelleDB/0.0.1/ \
