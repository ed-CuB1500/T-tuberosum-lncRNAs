# Filter by protein homology

## count_table

| ID file                                                                      | Filter                                               | `wc -l` | %       |
| ---------------------------------------------------------------------------- | ---------------------------------------------------- | ------- | ------- |
| #Transcriptome_Trinity                                                       | Complete transcriptome                               | 297,918 | 100     |
| #sortedIDs.txt (from #Transcripts_cpfilter1.fasta, = #1filter_sortedids.txt) | [[Coding potential classifiers]] *Complete filter 1* | 256,981 | 86.259  |
| #swiss_tair_flagged_diamond_ids.txt                                          | [[Protein checks#diamond]]                           | 94,038  | 31.565  |
| #isoform_level_coding_ids.txt                                                | [[Protein checks#InterProScan]]                      | 60,914  | 20.447  |
| #ips_only_ids.txt                                                            | [[Protein checks#InterProScan]]                      | 4,372   | 1.468   |
| #combined_ips_d_coding_ids.txt (= #2filter_sortedids.txt)                    | *Complete filter 2*                                  | 98,410  | 33.0326 |
| #high_confidence_lncrna_ids.txt                                              | **Complete first objective**                         | 158,571 | 53.226  |


## Alignment to protein databases
### diamond

#### database download

```
###################################
###                             ###
### New search==== 25 september ###
###                             ### 
###################################

Only swissprot (taxonomy_id:33090) --42,106

https://rest.uniprot.org/uniprotkb/stream?compressed=true&format=fasta&includeIsoform=true&query=%28%28taxonomy_id%3A33090%29%29+AND+%28reviewed%3Atrue%29

```

#### command-line download

=== new db ** 25 september ===

===swissprot===
(taxonomy_id:33090) --> 42106 hits (no clue why less than real count)
Canonical & isoform

```sh
curl -sL -o /dev/null -w "%{http_code} %{size_download}\n" "https://rest.uniprot.org/uniprotkb/stream?compressed=true&format=fasta&includeIsoform=true&query=%28%28taxonomy_id%3A33090%29%29+AND+%28reviewed%3Atrue%29"
200 10991509 *25 sept*

wget "https://rest.uniprot.org/uniprotkb/stream?compressed=true&format=fasta&includeIsoform=true&query=%28%28taxonomy_id%3A33090%29%29+AND+%28reviewed%3Atrue%29" -O swissprot_viridiplantae_all.fasta.gz

===TAIR=====
(from 'ensembl' server)
grep -c "^>" tair10.pep
48321

curl -sL -o /dev/null -w "%{http_code} %{size_download}\n" "https://ftp.ensemblgenomes.ebi.ac.uk/pub/plants/current/fasta/arabidopsis_thaliana/pep/Arabidopsis_thaliana.TAIR10.pep.all.fa.gz"
200 9698724

wget "https://ftp.ensemblgenomes.ebi.ac.uk/pub/plants/current/fasta/arabidopsis_thaliana/pep/Arabidopsis_thaliana.TAIR10.pep.all.fa.gz" -O tair10.pep.gz

===concatenation===

cat swissprot_viridiplantae_all.fasta.gz tair10.pep.gz > catd_db.pep

seqkit rmdup -s catd_db.pep -o swissprot_tair_ndp.pep
[INFO] 27998 duplicated records removed

grep -c "^>" swissprot_tair_ndp.pep
65192

```

#### conda

```sh
conda create -n diamond_ecb -c bioconda -c conda-forge diamond
```

#### sbatch `diamond.sh`

```shell
#!/bin/bash

#SBATCH --job-name=lnc_diamond
#SBATCH -J diamond
#SBATCH -p debug
#SBATCH -n 1
#SBATCH -N 1
#SBATCH -c 16
#SBATCH --mem=32G
#SBATCH -w hpc02-w010
#SBATCH -o out_%x_%j.out
#SBATCH -e err_%x_%j.err

echo "=====INICIO======"

set -euo pipefail
source /zine/HPC02S1/miniconda3/etc/profile.d/conda.sh
conda activate diamond_ecb


echo "=====Input_directories========="
Ttub_main=/zine/HPC02S1/lncRNA_Ttub
swissprot_tair=$Ttub_main/databases/swissprot_tair_ndp.pep
transcripts=$Ttub_main/diamond/Transcripts_cpfilter1.fasta
diamond=$Ttub_main/diamond


echo "====sbcast===="

tmp_fasta="/tmp/Transcripts_cpfilter1.fasta"

rm -f "$tmp_fasta"
if [[ -e "$tmp_fasta" ]];
	then echo "Could not remove stale $tmp_fasta - aborting"
	exit 1
fi


tmp_swissprot_tair=/tmp/swissprot_tair_ndp.pep

rm -f "$tmp_swissprot_tair"
if [[ -e "$tmp_swissprot_tair" ]];
	then echo "Could not remove stale $tmp_swissprot_tair - aborting"
	exit 1
fi

sbcast "$transcripts" "$tmp_fasta" \
&& echo "First filter fasta copied to /tmp" || \
{ echo "sbcast failed for Transcripts_cpfilter1.fasta"; exit 1; }

sbcast "$swissprot_tair" "$tmp_swissprot_tair" \
&& echo "swissprot+tair db copied to /tmp" || { echo "sbcast failed for swissprot+tair db"; exit 1; }


echo "=====diamond database setting========"

diamond makedb \
	--in "$swissprot_tair" \
	--db "$diamond/swissprot_tair.dmnd" \
	--threads "$SLURM_CPUS_PER_TASK"

swiss_tair_diamondDB="$diamond/swissprot_tair.dmnd"
ls -la "$swiss_tair_diamondDB" && echo "MAKEDB: SUCCESS" || exit 1


echo "=====diamond BLASTx========"

diamond blastx \
  --query "$transcripts" \
  --db "$swiss_tair_diamondDB" \
  --ultra-sensitive \
  -b 1 -c 4 \
  --evalue 1e-5 \
  --max-target-seqs 1 \
  --outfmt 6 \
  --out "$diamond/swiss_tair_diamond_hits.tsv"

head -2 "$diamond/swiss_tair_diamond_hits.tsv" \
	&& echo "DIAMOND: SUCCESS" || exit 1


echo "=====FIN======"

cut -f1 "$diamond/swiss_tair_diamond_hits.tsv" | sort -u > "$diamond/swiss_tair_flagged_diamond.txt"

wc -l "$diamond/swiss_tair_flagged_diamond.txt"

```

##### Out

```sh
wc -l

94038 swiss_tair_flagged_diamond.txt
102178 flagged_diamond.txt #complete db

```

### ORF, known domains

#### TransDecoder
##### conda

```bash
conda env remove -n transdecoder_ecb

conda create -n transdecoder_ecb -c bioconda -c conda-forge seqkit "transdecoder=5.5.0" --yes
# base 6.0.0 version dod not work, had to use the second to last
```

##### loop to watch `.out`:
```bash
jobid=$id

while true; do
    clear
    echo "=== $(date '+%H:%M:%S') ==="
    cat err_transdecoder_$jobid.err
    sleep 1
done

tail -f err_transdecoder_12619.err
```

#### SBATCH: `translation.sh`
```sh
#!/bin/bash

#SBATCH --job-name=tdc_translation
#SBATCH -J transdecoder
#SBATCH -p debug
#SBATCH -n 1
#SBATCH -N 1
#SBATCH -w hpc02-w010
#SBATCH -o out_%x_%j.out
#SBATCH -e err_%x_%j.err

echo "=====INICIO======"

set -euo pipefail
source /zine/HPC02S1/miniconda3/etc/profile.d/conda.sh
conda activate transdecoder_ecb


echo "=====Input_directories======"
Ttub_main=/zine/HPC02S1/lncRNA_Ttub
transcripts=$Ttub_main/diamond/clean_transcripts_cpfilter1.fasta
outdir=$Ttub_main/cpfilter1_translation


echo "====sbcast===="

tmp_fasta=/tmp/Transcripts_cpfilter1.fasta

rm -f "$tmp_fasta"
if [[ -e "$tmp_fasta" ]];
	then echo "Could not remove stale $tmp_fasta - aborting"
	exit 1
fi

trap 'rm -f "$tmp_fasta"' EXIT

sbcast "$transcripts" "$tmp_fasta" \
&& echo "First filter clean fasta copied to /tmp" || \
{ echo "sbcast failed for clean_transcripts_cpfilter1.fasta"; exit 1; }


echo "=====TransDecoder_translation========"

TransDecoder.LongOrfs \
	-t "$tmp_fasta" \
	-m 100 \
	-O "$outdir" \
&& echo "TransDecoder.LongOrfs: SUCCESS" || { echo "TransDecoder.LongOrfs: FAILED"; exit 1; }


echo "=====FIN======"
```

##### Out: #longest_orfs.pep

```
>TRINITY_DN9696_c0_g1_i10.p1 type:complete gc:universal TRINITY_DN9696_c0_g1_i10:782-264(-)
MADSNSGTESSNGSSTTQEPDKPTQMEPFRMPSMEEMRAQNVWNNCAIRSVFSGIMGGGLGFAMGMLLGALDNPIMQDQMSGKQQFIYTAKQMGSRSWGSAKTFAIMGFVFSAAECVVEKARAKHDTTNTVVAGCVTGGTMSAKGGPKAACIGCAGFATFSVLIEKFLDRHS*

```
### InterProScan

> This is an integrative command that runs multiple tools simultaneously. Can even be used for annotation with GO terms, might run again with candidates.

#### conda and db installation
#conda interproscan
```bash
conda create -n interproscan_ecb -c bioconda -c conda-forge interproscan
```

##### Final message of env. installation:
```
Commands:
=========
# See here for latest db available: https://github.com/ebi-pf-team/interproscan or http://ftp.ebi.ac.uk/pub/software/unix/iprscan/5/
# Set versions
version_major=5.59
version_minor=91.0
CONDA_PREFIX=/the/path/to/your/interproscan/conda/env/

# get the md5 of the databases
wget http://ftp.ebi.ac.uk/pub/software/unix/iprscan/5/${version_major}-${version_minor}/interproscan-${version_major}-${version_minor}-64-bit.tar.gz.md5
# get the databases (with core because much faster to download)
wget http://ftp.ebi.ac.uk/pub/software/unix/iprscan/5/${version_major}-${version_minor}/interproscan-${version_major}-${version_minor}-64-bit.tar.gz
# checksum
md5sum -c interproscan-${version_major}-${version_minor}-64-bit.tar.gz.md5
# untar gz
tar xvzf interproscan-${version_major}-${version_minor}-64-bit.tar.gz
# remove the sample DB bundled by default
rm -rf $CONDA_PREFIX/share/InterProScan/data/
# copy the new db
cp -r interproscan-${version_major}-${version_minor}/data $CONDA_PREFIX/share/InterProScan/


INFO:
====
Phobius (licensed software), SignalP, SMART (licensed components) and TMHMM use
licensed code and data provided by third parties. If you wish to run these
analyses it will be necessary for you to obtain a licence from the vendor and
configure your local InterProScan installation to use them.
(see more information in $CONDA_PREFIX/share/InterProScan/data/<db>)
```

##### extracted commands from this message (ran interactively):
#loop 

```sh
# Set versions
	version_major=5.59
	version_minor=91.0

# get the md5 of the databases
	wget -c http://ftp.ebi.ac.uk/pub/software/unix/iprscan/5/${version_major}-${version_minor}/interproscan-${version_major}-${version_minor}-64-bit.tar.gz.md5

# get the databases (with core because much faster to download)
	wget -c http://ftp.ebi.ac.uk/pub/software/unix/iprscan/5/${version_major}-${version_minor}/interproscan-${version_major}-${version_minor}-64-bit.tar.gz \
	&& echo "Database archive downloaded" \
	|| { echo "Failed to download database archive"; exit 1; }

found a way to leave a job running for hours without keeping the ssh connection: (better not to use it, rather use an sbatch)
		tmux attach -t ipscan
			to escape, ctrl+b + d
	creates a new "terminal" to attach and detach
	
	Runs in the background, can disconnect and will continue. -c flag will continue if cancelled, as 
		Loop to watch the installation:
		while true; do
			echo "=== $(date '+%H:%M:%S') ==="
		    ls -l --color interproscan-5.59-91.0-64-bit.tar.gz
		    sleep 20
		done | tee -a log.txt

# checksum
	md5sum -c interproscan-${version_major}-${version_minor}-64-bit.tar.gz.md5
	
	#	Out: interproscan-5.59-91.0-64-bit.tar.gz: OK

# untar gz
	tar xvzf interproscan-${version_major}-${version_minor}-64-bit.tar.gz

# remove the sample DB bundled by default
	rm -rf $CONDA_PREFIX/share/InterProScan/data/

# copy the new db
	cp -r interproscan-${version_major}-${version_minor}/data $CONDA_PREFIX/share/InterProScan/

# verification
du -sh "$CONDA_PREFIX/share/InterProScan/data/"
ls "$CONDA_PREFIX/share/InterProScan/data/"

```

#### #SBATCH ips trial + real

##### loop to check progress:

```sh
while true; do
	echo "=== $(date '+%H:%M:%S') ==="
	tail -1 *out
	sleep 20
done
```

#####  #SBATCH interproscan test: `test.sh`

```bash
#!/bin/bash

#SBATCH --job-name=ips_test
#SBATCH -J ips_test
#SBATCH -p debug
#SBATCH -n 1
#SBATCH -N 1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH -w hpc02-w010
#SBATCH -o out_%x_%j.out
#SBATCH -e err_%x_%j.err

echo "=====INICIO======"

set -euo pipefail
source /zine/HPC02S1/miniconda3/etc/profile.d/conda.sh
conda activate interproscan_ecb


echo "=====Input_directories======"
Ttub_main="/zine/HPC02S1/lncRNA_Ttub"
pep_input="$Ttub_main/cpfilter1_translation/Transcripts_cpfilter1.fasta.transdecoder_dir/longest_orfs.pep"
outdir="$Ttub_main/interproscan_test"


echo "====Build_test_subset===="

tmp_pep=/tmp/ips_test_${SLURM_JOB_ID}.pep

seqkit sample -n 100 "$pep_input" > "$tmp_pep" \
    && echo "Test subset built: $tmp_pep" \
    || { echo "Failed to build test subset"; exit 1; }

n_seqs=$(grep -c "^>" "$tmp_pep")

echo "Subset contains $n_seqs sequences"
if [[ "$n_seqs" -eq 0 ]]; then
	echo "Sampling produced zero sequences - aborting"
	exit 1
fi

sed -i '/^>/!s/\*//g' "$tmp_pep" \
    && echo "Stripped asterisks from sequence lines" \
    || { echo "Failed to strip asterisks"; exit 1; }

trap 'rm -f "$tmp_pep"' EXIT


echo "====Confirm_version===="

conda list interproscan | grep -i interproscan || true
ls "$CONDA_PREFIX/share/InterProScan/data/" || echo "WARNING: data/ dir empty or missing"


echo "=====InterProScan_test_run======"

mkdir -p "$outdir"

interproscan.sh \
    -i "$tmp_pep" \
    -d "$outdir" \
    -appl Pfam,PANTHER,AntiFam \
    -f tsv \
    -dp \
    --cpu ${SLURM_CPUS_PER_TASK} \
&& echo "InterProScan test: SUCCESS" || { echo "InterProScan test: FAILED"; exit 1; }


echo "=====Check_output======"

ls -la "$outdir"
echo "---- first lines of TSV ----"
head "$outdir"/*.tsv 2>/dev/null || echo "No .tsv output found - check err log"


echo "=====FIN======"
```

##### ips test #output
```
=====INICIO======
=====Input_directories======
====Build_test_subset====
Test subset built: /tmp/ips_test_12669.pep
Subset contains 100 sequences
Stripped asterisks from sequence lines
====Confirm_version====
# packages in environment at /zine/HPC02S1/miniconda3/envs/interproscan_ecb:

interproscan              5.59_91.0            hec16e2b_1    bioconda
antifam

cdd

funfam
gene3d 
hamap 
panther  
pfam
phobius   
pirsf
pirsr
prints
prosite
sfld
smart
superfamily
tigrfam
tmhmm
=====InterProScan_test_run======
30/09/2026 16:25:13:621 Welcome to InterProScan-5.59-91.0
30/09/2026 16:25:13:623 Running InterProScan v5 in STANDALONE mode... on Linux
30/09/2026 16:25:22:573 RunID: hpc02-w010.javeriana.edu.co_20260930_162521969_9fqx
30/09/2026 16:25:35:556 Loading file /tmp/ips_test_12669.pep
30/09/2026 16:25:35:557 Running the following analyses:
[AntiFam-7.0,PANTHER-17.0,Pfam-35.0]
Pre-calculated match lookup service DISABLED.  Please wait for match calculations to complete...
30/09/2026 16:25:43:112 26% completed
30/09/2026 16:27:04:329 52% completed
30/09/2026 16:31:49:927 78% completed
30/09/2026 16:31:55:077 91% completed
30/09/2026 16:32:04:417 100% done:  InterProScan analyses completed
2026-09-30 16:32:04,929 [main] [uk.ac.ebi.interpro.scan.jms.main.Run:1801] WARN - deleteWorkingDirectoryOnCompletion : false      

InterProScan test: SUCCESS                                       

=====Check_output======
total 32           
drwxr-xr-x  2 1001296318 zineusers   109 Sep 30 16:32 .
drwxrwxrwx 16 1001296318 zineusers  4096 Sep 29 23:10 ..
-rw-r--r--  1 1001296318 zineusers     0 Sep 29 15:57 ips_test_12667.pep.tsv
-rw-r--r--  1 1001296318 zineusers     0 Sep 29 16:30 ips_test_12668.pep.tsv
-rw-r--r--  1 1001296318 zineusers 25223 Sep 30 16:32 ips_test_12669.pep.tsv
---- first lines of TSV ----
==> /zine/HPC02S1/lncRNA_Ttub/interproscan_test/ips_test_12667.pep.tsv <==
==> /zine/HPC02S1/lncRNA_Ttub/interproscan_test/ips_test_12668.pep.tsv <==
==> /zine/HPC02S1/lncRNA_Ttub/interproscan_test/ips_test_12669.pep.tsv <==
TRINITY_DN2957_c0_g1_i13.p1     0fd4f3403e77b1080df9697ba5d886ff        362     Pfam    PF00254 FKBP-type peptidyl-prolyl cis-trans isomerase   65      158
2.2E-14 T       30-09-2026      IPR001179       FKBP-type peptidyl-prolyl cis-trans isomerase domain

TRINITY_DN2957_c0_g1_i13.p1     0fd4f3403e77b1080df9697ba5d886ff        362     PANTHER PTHR11242       ARYL HYDROCARBON RECEPTOR INTERACTING PROTEIN RELATED      96      337     1.5E-72 T       30-09-2026      IPR039663       AIP/AIPL1/TTC9                                                                     

TRINITY_DN34010_c0_g2_i1.p2     1e351ad95e55ae41e7954510c0ec18c2        142     Pfam    PF00989 PAS fold        98      141     1.0E-8  T       30-09-2026IPR013767        PAS fold

TRINITY_DN8584_c0_g1_i6.p1      d6cad35f65c9e2953625edf0debd0c9d        470     PANTHER PTHR11183       GLYCOGENIN SUBFAMILY MEMBER     28      345     7.7E-57    T       30-09-2026      -       -

TRINITY_DN541_c0_g1_i8.p1       4fd0d24dc826a5d0f83072ee8ea51937        174     PANTHER PTHR45663       GEO12009P1      69      171     5.4E-37 T30-09-2026 -       -

TRINITY_DN541_c0_g1_i8.p1       4fd0d24dc826a5d0f83072ee8ea51937        174     Pfam    PF00085 Thioredoxin     69      167     1.3E-30 T       30-09-2026IPR013766        Thioredoxin domain

TRINITY_DN30900_c1_g1_i10.p1    0eccaa8bb90e903c80a3247907c89485        808     Pfam    PF16770 Regulator of Ty1 transposition protein 107 BRCT domain  588664     5.0E-7  T       30-09-2026      IPR001357       BRCT domain

TRINITY_DN30900_c1_g1_i10.p1    0eccaa8bb90e903c80a3247907c89485        808     PANTHER PTHR23196       PAX TRANSCRIPTION ACTIVATION DOMAIN INTERACTING PROTEIN    389     786     2.7E-109        T       30-09-2026      -       -       

TRINITY_DN11481_c0_g1_i7.p1     3a952e93fe84e88158ccf17afce16293        237     Pfam    PF00743 Flavin-binding monooxygenase-like       41      153     6.6E-15    T       30-09-2026      IPR020946       Flavin monooxygenase-like                                                                                  

TRINITY_DN11481_c0_g1_i7.p1     3a952e93fe84e88158ccf17afce16293        237     PANTHER PTHR23023       DIMETHYLANILINE MONOOXYGENASE   41      219     8.8E-37    T       30-09-2026      -       -

=====FIN======
```

#### #SBATCH real scan: `domain_search.sh`
```sh
#!/bin/bash

#SBATCH --job-name=interproscan_scan
#SBATCH -J interproscan
#SBATCH -p debug
#SBATCH -n 1
#SBATCH -N 1
#SBATCH --cpus-per-task=12
#SBATCH --mem=48G
#SBATCH -w hpc02-w010
#SBATCH -o out_%x_%j.out
#SBATCH -e err_%x_%j.err

echo "=====INICIO======"

set -euo pipefail
source /zine/HPC02S1/miniconda3/etc/profile.d/conda.sh

conda activate interproscan_ecb


echo "=====Input_directories======"

Ttub_main="/zine/HPC02S1/lncRNA_Ttub"
interproscan="$Ttub_main/interproscan"
orfs="$interproscan/longest_orfs.pep"
outdir="$interproscan/interproscan_out"
mkdir -p "$outdir"

echo "=====Verbosity and asterisk strip======"

n_seqs=$(grep -c "^>" "$orfs")
echo "Subset contains $n_seqs sequences"

clean_orfs="$interproscan/clean_longest_orfs.pep"

seqkit replace -p "\s.+" "$orfs" | sed '/^>/!s/\*//g' > "$clean_orfs" \
    && echo "Stripped asterisks from sequence lines" \
    || { echo "Failed to strip asterisks"; exit 1; }

n_seqs_clean=$(grep -c "^>" "$clean_orfs")
echo "Cleaned subset contains $n_seqs_clean sequences"

if [[ "$n_seqs_clean" -ne "$n_seqs" ]]; then
    echo "WARNING: sequence count changed during cleaning ($n_seqs -> $n_seqs_clean)"
fi

echo "====sbcast===="

tmp_pep="/tmp/clean_longest_orfs.pep"
tmp_tmpdir="/tmp/ips_tempdir_${SLURM_JOB_ID}"

rm -f "$tmp_pep"
if [[ -e "$tmp_pep" ]]; then
    echo "Could not remove stale $tmp_pep before staging - aborting"
    exit 1
fi
trap 'rm -f "$tmp_pep"; rm -rf "$tmp_tmpdir"' EXIT

sbcast "$clean_orfs" "$tmp_pep" \
    && echo "ORF peptide fasta copied to /tmp" \
    || { echo "sbcast failed for clean_longest_orfs.pep"; exit 1; }

mkdir -p "$tmp_tmpdir"


echo "=====InterProScan======"

interproscan.sh \
    -i "$tmp_pep" \
    -d "$outdir" \
    -T "$tmp_tmpdir" \
    -appl Pfam,PANTHER,AntiFam \
    -f tsv \
    -dp \
    --cpu ${SLURM_CPUS_PER_TASK} \
&& echo "InterProScan: SUCCESS" || { echo "InterProScan: FAILED"; exit 1; }

echo "=====FIN======"
```

##### #output on interproscan lookup
 
```
=====INICIO======
=====Input_directories======
=====Verbosity and asterisk strip======
Subset contains 120556 sequences
Stripped asterisks from sequence lines
Cleaned subset contains 120556 sequences
====sbcast====
ORF peptide fasta copied to /tmp
=====InterProScan======
30/09/2026 20:00:51:261 Welcome to InterProScan-5.59-91.0
30/09/2026 20:00:51:262 Running InterProScan v5 in STANDALONE mode... on Linux
30/09/2026 20:00:58:861 RunID: hpc02-w010.javeriana.edu.co_20260930_200058337_ee81
30/09/2026 20:01:12:006 Loading file /tmp/clean_longest_orfs.pep
30/09/2026 20:01:12:008 Running the following analyses:
[AntiFam-7.0,PANTHER-17.0,Pfam-35.0]
Pre-calculated match lookup service DISABLED.  Please wait for match calculations to complete...
30/09/2026 20:02:07:505 Uploaded 88926 unique sequences for analysis
30/09/2026 21:07:43:783 25% completed
30/09/2026 22:07:44:100 32% completed
30/09/2026 23:07:44:392 39% completed
01/10/2026 00:07:40:972 90% completed
01/10/2026 00:15:50:120 100% done:  InterProScan analyses completed
2026-10-01 00:15:50,632 [main] [uk.ac.ebi.interpro.scan.jms.main.Run:1801] WARN - deleteWorkingDirectoryOnCompletion : false
InterProScan: SUCCESS
=====FIN======

```

#### out `pfam_panther_antifam.tsv` ID extraction

```sh
# sepaation of antifam and pfam+panther hits

# antifam
awk -F'\t' '$4 == "AntiFam"' pfam_panther_antifam.tsv > antifam_hits.tsv && wc -l antifam_hits.tsv

514 antifam_hits.tsv

# pfam+panther

awk -F'\t' '$4 == "Pfam" || $4 == "PANTHER"' pfam_panther_antifam.tsv > coding_evidence_hits.tsv && wc -l coding_evidence_hits.tsv

149871 coding_evidence_hits.tsv

# the per-ORF detail you already have — keep this as your audit trail
cp coding_evidence_hits.tsv orf_level_coding_evidence.tsv

# collapse to isoform level only for the merge step
awk -F'\t' '{print $1}' coding_evidence_hits.tsv \
    | sed -E 's/\.p[0-9]+$//' \
    | sort -u \
    > isoform_level_coding_ids.txt

cat isoform_level_coding_ids.txt swiss_tair_flagged_diamond.txt | sort -u > combinedipsd_coding_ids.txt && wc -l * && ls -l

98410 combinedipsd_coding_ids.txt
60914 isoform_level_coding_ids.txt
94038 swiss_tair_flagged_diamond.txt
253362 total

total 6152
-rw-r--r-- 1 eduardo-carriazob zineusers 2445798 Oct  1 11:04 combinedipsd_coding_ids.txt
-rw-r--r-- 1 eduardo-carriazob zineusers 1508287 Oct  1 11:02 isoform_level_coding_ids.txt
-rw-r--r-- 1 eduardo-carriazob zineusers 2335627 Oct  1 11:01 swiss_tair_flagged_diamond.txt

# the 4372 IDs that only IPS flagged
# comm command combines files into columns, 
comm -23 <(sort isoform_level_coding_ids.txt) <(sort swiss_tair_flagged_diamond.txt) > ips_only_ids.txt
wc -l ips_only_ids.txt

4372 ips_only_ids.txt

```


# Structural annotation with FEELnc_classifier.pl


