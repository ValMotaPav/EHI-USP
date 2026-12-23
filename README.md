Login:
```
ssh -J valentina.pavelecini@marfim.lad.pucrs.br valentina.pavelecini@pantanal.lad.pucrs.br
```
```
cd /labgenomaarea2/valentina.pavelecini

```

Pipeline: https://www.earthhologenome.org/bioinformatics/index.html  

Fluxograma: https://www.canva.com/design/DAHUDcTIaEc/Z9jiEwyVO9jZrfU_UPkavA/edit?ui=e30  

# Objetivo
Reconstruir um genoma procariótico a partir dos reads metagenômicos de amostra de água, produzindo um MAG (Metagenome-Assembled Genome)

# Realizando o primeiro passo da pipeline do EHI: filtro de qualidade

## 31/08/2026

```
2.1 Quality-filtering
Raw sequencing data require an initial preprocessing to get rid off low-quality nucleotides and reads, as well as any remains of sequencing adaptors that can mess around in the downstream analyses. An efficient way to do so is to use the software fastp, which can perform all above-mentioned operations in a single go and directly on compressed files.
fastp \
    --in1 {input.r1i} --in2 {input.r2i} \
    --out1 {output.r1o} --out2 {output.r2o} \
    --trim_poly_g \
    --trim_poly_x \
    --low_complexity_filter \
    --n_base_limit 5 \
    --qualified_quality_phred 20 \
    --length_required 60 \
    --thread {threads} \
    --html {output.fastp_html} \
    --json {output.fastp_json} \
    --adapter_sequence {params.adapter1} \
    --adapter_sequence_r2 {params.adapter2}
```

Primeiro faremos um teste com apenas um arquivo de Raw_Data.  
Para os adaptadores, clonamos o workflow da EHI utilizando ```git clone https://github.com/earthhologenome/EHI_bioinformatics.git``` e procuramos pelos adaptadores padrão Illumina utilizados na pipeline com
```grep -R "adapter1\|adapter2" /labgenomaarea2/valentina.pavelecini/EHI/EHI_bioinformatics```, que nos revela que os adaptadores são ```AGATCGGAAGAGCACACGTCTGAACTCCAGTCA``` para R1 e ```AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT``` para R2:

```
/labgenomaarea2/valentina.pavelecini/EHI/EHI_bioinformatics/0_Code/configs/1_Preprocess_QC_config.yaml:adapter1: AGATCGGAAGAGCACACGTCTGAACTCCAGTCA
/labgenomaarea2/valentina.pavelecini/EHI/EHI_bioinformatics/0_Code/configs/1_Preprocess_QC_config.yaml:adapter2: AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT
/labgenomaarea2/valentina.pavelecini/EHI/EHI_bioinformatics/0_Code/1_Preprocess_QC.snakefile:        adapter1 = expand("{adapter1}", adapter1=config['adapter1']),
/labgenomaarea2/valentina.pavelecini/EHI/EHI_bioinformatics/0_Code/1_Preprocess_QC.snakefile:        adapter2 = expand("{adapter2}", adapter2=config['adapter2'])
/labgenomaarea2/valentina.pavelecini/EHI/EHI_bioinformatics/0_Code/1_Preprocess_QC.snakefile:            --adapter_sequence {params.adapter1} \
```

E então rodamos o comando:
```
fastp \
    --in1 /labgenomaarea2/valentina.pavelecini/raw_data/TF-2587-PM-1-A_S5_L001_R1_001.fastq.gz \
    --in2 /labgenomaarea2/valentina.pavelecini/raw_data/TF-2587-PM-1-A_S5_L001_R2_001.fastq.gz \
    --out1 /labgenomaarea2/valentina.pavelecini/EHI/filtrados/TF-2587-PM-1-A_R1.fastq.gz \
    --out2 /labgenomaarea2/valentina.pavelecini/EHI/filtrados/TF-2587-PM-1-A_R2.fastq.gz \
    --trim_poly_g \
    --trim_poly_x \
    --low_complexity_filter \
    --n_base_limit 5 \
    --qualified_quality_phred 20 \
    --length_required 60 \
    --thread 8 \
    --html /labgenomaarea2/valentina.pavelecini/EHI/TF-2587-PM-1-A_fastp.html \
    --json /labgenomaarea2/valentina.pavelecini/EHI/TF-2587-PM-1-A_fastp.json \
    --adapter_sequence AGATCGGAAGAGCACACGTCTGAACTCCAGTCA \
    --adapter_sequence_r2 AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT
```
Em que:
- ```fastp \``` executa o programa fastp, que irá remover adaptadores, filtrar reads de baixa qualidade, remover reads muito curtos, tratar sequências de baixa complexidade, fazer trimming Poly-G/Poly-X, e gerar relatórios.
- ```--in1 /labgenomaarea2/valentina.pavelecini/raw_data/TF-2587-PM-1-A_S5_L001_R1_001.fastq.gz \``` indica o arquivo de entrada do Read 1
- ```--in2 /labgenomaarea2/valentina.pavelecini/raw_data/TF-2587-PM-1-A_S5_L001_R2_001.fastq.gz \``` indica o arquivo de entrada do Read 2
- ```--out1 /labgenomaarea2/valentina.pavelecini/EHI/filtrados/TF-2587-PM-1-A_R1.fastq.gz \``` indica o arquivo de saída do Read 1, ou seja, o Read filtrado
- ```--out2 /labgenomaarea2/valentina.pavelecini/EHI/filtrados/TF-2587-PM-1-A_R2.fastq.gz \``` indica o arquivo de saída do Read 2, ou seja, o Read filtrado
- ```--trim_poly_g \``` realiza o trimming de Poly-G, que são sequências com muitos G consecutivos
- ```--trim_poly_x \``` realiza trimming de Poly-X, que são sequências com muitas bases iguais consecutivas
- ```--low_complexity_filter \``` é similar ao trimming de Poly-X, mas com sequências longas com pouca diversidade de bases, e portanto, pouca informação para algumas análises
- ```--n_base_limit 5 \``` estabelece o limite para filtragem bases desconhecidas, significa que reads com mais de 5 bases desconhecidas podem ser filtrados
- ```--qualified_quality_phred 20 \``` estabelece que 20 é o limite de qualidade da escala Phred das bases, ou seja, que a probabilidade de erro da base é menor (~1%) se o limite fosse 10 (10%)
- ```--length_required 60 \``` indica o comprimento mínimo de pares de bases permitido para um read após o trimming, caso contrário, ele é descartado
- ```--thread 8 \``` indica que 8 threads/CPUs poderão trabalhar paralelamente
- ```--html /labgenomaarea2/valentina.pavelecini/EHI/TF-2587-PM-1-A_fastp.html \``` indica o diretório em que será criado o relatório em formato HTML e seu nome, que poderá ser aberto em um navegador e fará análises como: qualidade antes/depois, quantidade de reads, bases, adaptadores, trimming, duplicação, distribuição de comprimento, etc.
- ```--json /labgenomaarea2/valentina.pavelecini/EHI/TF-2587-PM-1-A_fastp.json \``` indica o diretório em que será criado o relatório em formato JSON e seu nome, que poderá ser utilizado com o MultiQC para gerar um relatório geral para todas as sequências, em seguida.
- ```--adapter_sequence AGATCGGAAGAGCACACGTCTGAACTCCAGTCA \``` indica qual sequência adaptadora estamos utilizando para R1
- - ```--adapter_sequence_r2 AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT``` indica qual sequência adaptadora estamos utilizando para R2


Êxito:


```
Reduce worker threads to 2 due to CPU cores limit
Read1 before filtering:
total reads: 6589707
total bases: 995045757
Q20 bases: 974772737(97.9626%)
Q30 bases: 945056606(94.9762%)
Q40 bases: 0(0%)

Read2 before filtering:
total reads: 6589707
total bases: 995045757
Q20 bases: 966744610(97.1558%)
Q30 bases: 924231698(92.8833%)
Q40 bases: 0(0%)

Read1 after filtering:
total reads: 6442594
total bases: 914808225
Q20 bases: 904229986(98.8437%)
Q30 bases: 879472457(96.1374%)
Q40 bases: 0(0%)

Read2 after filtering:
total reads: 6442594
total bases: 914758959
Q20 bases: 899433314(98.3246%)
Q30 bases: 864863106(94.5455%)
Q40 bases: 0(0%)

Filtering result:
reads passed filter: 12885188
reads failed due to low quality: 130486
reads failed due to too many N: 1874
reads failed due to too short: 153640
reads failed due to low complexity: 4338
reads failed due to adapter dimer: 3888
reads with adapter trimmed: 3653530
bases trimmed due to adapters: 115675898
reads with polyX in 3' end: 43496
bases trimmed in polyX tail: 783414

Duplication rate: 18.4939%

Insert size peak (evaluated by paired-end reads): 151

JSON report: /labgenomaarea2/valentina.pavelecini/EHI/TF-2587-PM-1-A_fastp.json
HTML report: /labgenomaarea2/valentina.pavelecini/EHI/TF-2587-PM-1-A_fastp.html

fastp --in1 /labgenomaarea2/valentina.pavelecini/raw_data/TF-2587-PM-1-A_S5_L001_R1_001.fastq.gz --in2 /labgenomaarea2/valentina.pavelecini/raw_data/TF-2587-PM-1-A_S5_L001_R2_001.fastq.gz --out1 /labgenomaarea2/valentina.pavelecini/EHI/filtrados/TF-2587-PM-1-A_R1.fastq.gz --out2 /labgenomaarea2/valentina.pavelecini/EHI/filtrados/TF-2587-PM-1-A_R2.fastq.gz --trim_poly_g --trim_poly_x --low_complexity_filter --n_base_limit 5 --qualified_quality_phred 20 --length_required 60 --thread 8 --html /labgenomaarea2/valentina.pavelecini/EHI/TF-2587-PM-1-A_fastp.html --json /labgenomaarea2/valentina.pavelecini/EHI/TF-2587-PM-1-A_fastp.json --adapter_sequence AGATCGGAAGAGCACACGTCTGAACTCCAGTCA --adapter_sequence_r2 AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT
fastp v1.3.6, time used: 203 seconds
```

Observou-se que as threads foram diminuídas para 2 devido ao limite da CPU, e por isso esse valor será utilizado daqui pra frente.

______________________________________________________

Dado que o teste foi um sucesso, prosseguiremos com as outras 5 amostras.  
Vamos iniciar criando um script .sh com ```nano EHI_filtrados``` para automatizar esta etapa:  

```
#!/bin/bash

set -e

RAW="/labgenomaarea2/valentina.pavelecini/raw_data"
OUT="/labgenomaarea2/valentina.pavelecini/EHI/filtrados"
REPORT="/labgenomaarea2/valentina.pavelecini/EHI/relat_fastp"

mkdir -p "$OUT"
mkdir -p "$REPORT"

ADAPTER1="AGATCGGAAGAGCACACGTCTGAACTCCAGTCA"
ADAPTER2="AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT"

THREADS=2

samples=(
    "TF-2587-PM-5-A_S7_L001"
    "TF-2587-RF-1-B_S1_L001"
    "TF-2587-RF-2-B_S2_L001"
    "TF-2587-RF-4-B_S3_L001"
    "TF-2587-RF-5-B_S4_L001"
)

for sample in "${samples[@]}"; do

    echo "=========================================="
    echo "Processando: $sample"
    echo "Início: $(date)"
    echo "=========================================="

    fastp \
        --in1 "$RAW/${sample}_R1_001.fastq.gz" \
        --in2 "$RAW/${sample}_R2_001.fastq.gz" \
        --out1 "$OUT/${sample}_R1.fastq.gz" \
        --out2 "$OUT/${sample}_R2.fastq.gz" \
        --trim_poly_g \
        --trim_poly_x \
        --low_complexity_filter \
        --n_base_limit 5 \
        --qualified_quality_phred 20 \
        --length_required 60 \
        --thread "$THREADS" \
        --html "$REPORT/${sample}_fastp.html" \
        --json "$REPORT/${sample}_fastp.json" \
        --adapter_sequence "$ADAPTER1" \
        --adapter_sequence_r2 "$ADAPTER2"

    echo "Finalizado: $sample"
    echo "Fim: $(date)"
    echo ""

done

echo "=========================================="
echo "TODAS AS 5 AMOSTRAS FORAM PROCESSADAS"
echo "Fim: $(date)"
echo "=========================================="
```

Em que:
- ```#!/bin/bash``` indica que os comandos no arquivos devem ser executados utilizando o interpretador Bash
- ```set -e``` indica que se algum comando apresentar erro, o script será interrompido
- ```RAW="/labgenomaarea2/valentina.pavelecini/raw_data"``` cria uma variável chamada RAW, que se refere ao caminho do diretório "/labgenomaarea2/valentina.pavelecini/raw_data"
- ```OUT="/labgenomaarea2/valentina.pavelecini/EHI/filtrados"``` cria uma variável chamada OUT, que se refere ao caminho do diretório "/labgenomaarea2/valentina.pavelecini/EHI/filtrados", o qual será usado para colocar os arquivos pós-filtragem
- ```REPORT="/labgenomaarea2/valentina.pavelecini/EHI/relat_fastp"``` cria uma variável chamada REPORT, que se refere ao caminho do diretório "/labgenomaarea2/valentina.pavelecini/EHI/filtrados", o qual será usado para colocar os relatórios
- ```mkdir -p "$OUT"``` cria um diretório do correspondente á variável OUT. -p indica que ele só será criado caso já não existir
- ```mkdir -p "$REPORT"``` cria um diretório do correspondente á variável REPORT. -p indica que ele só será criado caso já não existir
- ```ADAPTER1="AGATCGGAAGAGCACACGTCTGAACTCCAGTCA"``` cria a variável ADAPTER1 que indica o adaptador de R1
- ```ADAPTER2="AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT"``` cria a variável ADAPTER2 que indica o adaptador de R2
- ```THREADS=2``` limita as threads/CPU para 2, como feito automaticamente antes
-
```
samples=(
    "TF-2587-PM-5-A_S7_L001"
    "TF-2587-RF-1-B_S1_L001"
    "TF-2587-RF-2-B_S2_L001"
    "TF-2587-RF-4-B_S3_L001"
    "TF-2587-RF-5-B_S4_L001"
)
```
indica as 5 amostras restantes para analisar  

- ```
  for sample in "${samples[@]}"; do

    echo "=========================================="
    echo "Processando: $sample"
    echo "Início: $(date)"
    echo "=========================================="

    fastp \
        --in1 "$RAW/${sample}_R1_001.fastq.gz" \
        --in2 "$RAW/${sample}_R2_001.fastq.gz" \
        --out1 "$OUT/${sample}_R1.fastq.gz" \
        --out2 "$OUT/${sample}_R2.fastq.gz" \
        --trim_poly_g \
        --trim_poly_x \
        --low_complexity_filter \
        --n_base_limit 5 \
        --qualified_quality_phred 20 \
        --length_required 60 \
        --thread "$THREADS" \
        --html "$REPORT/${sample}_fastp.html" \
        --json "$REPORT/${sample}_fastp.json" \
        --adapter_sequence "$ADAPTER1" \
        --adapter_sequence_r2 "$ADAPTER2"

    echo "Finalizado: $sample"
    echo "Fim: $(date)"
    echo ""
```
done

echo "=========================================="
echo "TODAS AS 5 AMOSTRAS FORAM PROCESSADAS"
echo "Fim: $(date)"
echo "=========================================="
```
indica que para cada amostra em samples, fastp será executado seguindo o comando que realizamos no teste, substituindo cada parâmetro pela variável correspondente. Além disso, serão ecoados no terminal indicadores de início/fim do(s) processo(s), acompanhado da data e hora de início e fim.


## 02/09/2026

Rodando o script automatizado com ```bash EHI_filtragem.sh```, que retornou:
```
==========================================
Processando: TF-2587-PM-5-A_S7_L001
Início: Wed Sep  2 08:50:08 -03 2026
==========================================
Read1 before filtering:
total reads: 9985759
total bases: 1507849609
Q20 bases: 1480418421(98.1808%)
Q30 bases: 1436979655(95.2999%)
Q40 bases: 0(0%)

Read2 before filtering:
total reads: 9985759
total bases: 1507849609
Q20 bases: 1464950014(97.1549%)
Q30 bases: 1400006136(92.8479%)
Q40 bases: 0(0%)

Read1 after filtering:
total reads: 9798845
total bases: 1413505653
Q20 bases: 1397961173(98.9003%)
Q30 bases: 1360623963(96.2588%)
Q40 bases: 0(0%)

Read2 after filtering:
total reads: 9798845
total bases: 1413424118
Q20 bases: 1388147223(98.2117%)
Q30 bases: 1331828682(94.2271%)
Q40 bases: 0(0%)

Filtering result:
reads passed filter: 19597690
reads failed due to low quality: 183926
reads failed due to too many N: 2848
reads failed due to too short: 180998
reads failed due to low complexity: 4658
reads failed due to adapter dimer: 1398
reads with adapter trimmed: 4164630
bases trimmed due to adapters: 141649715
reads with polyX in 3' end: 60749
bases trimmed in polyX tail: 1034931

Duplication rate: 42.0141%

Insert size peak (evaluated by paired-end reads): 152

JSON report: /labgenomaarea2/valentina.pavelecini/EHI/fastp_reports/TF-2587-PM-5-A_S7_L001_fastp.json
HTML report: /labgenomaarea2/valentina.pavelecini/EHI/fastp_reports/TF-2587-PM-5-A_S7_L001_fastp.html

fastp --in1 /labgenomaarea2/valentina.pavelecini/raw_data/TF-2587-PM-5-A_S7_L001_R1_001.fastq.gz --in2 /labgenomaarea2/valentina.pavelecini/raw_data/TF-2587-PM-5-A_S7_L001_R2_001.fastq.gz --out1 /labgenomaarea2/valentina.pavelecini/EHI/filtrados/TF-2587-PM-5-A_S7_L001_R1.fastq.gz --out2 /labgenomaarea2/valentina.pavelecini/EHI/filtrados/TF-2587-PM-5-A_S7_L001_R2.fastq.gz --trim_poly_g --trim_poly_x --low_complexity_filter --n_base_limit 5 --qualified_quality_phred 20 --length_required 60 --thread 2 --html /labgenomaarea2/valentina.pavelecini/EHI/fastp_reports/TF-2587-PM-5-A_S7_L001_fastp.html --json /labgenomaarea2/valentina.pavelecini/EHI/fastp_reports/TF-2587-PM-5-A_S7_L001_fastp.json --adapter_sequence AGATCGGAAGAGCACACGTCTGAACTCCAGTCA --adapter_sequence_r2 AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT
fastp v1.3.6, time used: 317 seconds
Finalizado: TF-2587-PM-5-A_S7_L001
Fim: Wed Sep  2 08:55:26 -03 2026

==========================================
Processando: TF-2587-RF-1-B_S1_L001
Início: Wed Sep  2 08:55:26 -03 2026
==========================================
Read1 before filtering:
total reads: 27153134
total bases: 4100123234
Q20 bases: 4032254733(98.3447%)
Q30 bases: 3914129614(95.4637%)
Q40 bases: 0(0%)

Read2 before filtering:
total reads: 27153134
total bases: 4100123234
Q20 bases: 4000837905(97.5785%)
Q30 bases: 3838615384(93.622%)
Q40 bases: 0(0%)

Read1 after filtering:
total reads: 26644982
total bases: 3820107019
Q20 bases: 3779236655(98.9301%)
Q30 bases: 3680215874(96.338%)
Q40 bases: 0(0%)

Read2 after filtering:
total reads: 26644982
total bases: 3820003784
Q20 bases: 3760197317(98.4344%)
Q30 bases: 3621180897(94.7952%)
Q40 bases: 0(0%)

Filtering result:
reads passed filter: 53289964
reads failed due to low quality: 502976
reads failed due to too many N: 7526
reads failed due to too short: 464238
reads failed due to low complexity: 25710
reads failed due to adapter dimer: 15854
reads with adapter trimmed: 12754373
bases trimmed due to adapters: 433310480
reads with polyX in 3' end: 172548
bases trimmed in polyX tail: 3464229

Duplication rate: 39.1692%

Insert size peak (evaluated by paired-end reads): 151

JSON report: /labgenomaarea2/valentina.pavelecini/EHI/fastp_reports/TF-2587-RF-1-B_S1_L001_fastp.json
HTML report: /labgenomaarea2/valentina.pavelecini/EHI/fastp_reports/TF-2587-RF-1-B_S1_L001_fastp.html

fastp --in1 /labgenomaarea2/valentina.pavelecini/raw_data/TF-2587-RF-1-B_S1_L001_R1_001.fastq.gz --in2 /labgenomaarea2/valentina.pavelecini/raw_data/TF-2587-RF-1-B_S1_L001_R2_001.fastq.gz --out1 /labgenomaarea2/valentina.pavelecini/EHI/filtrados/TF-2587-RF-1-B_S1_L001_R1.fastq.gz --out2 /labgenomaarea2/valentina.pavelecini/EHI/filtrados/TF-2587-RF-1-B_S1_L001_R2.fastq.gz --trim_poly_g --trim_poly_x --low_complexity_filter --n_base_limit 5 --qualified_quality_phred 20 --length_required 60 --thread 2 --html /labgenomaarea2/valentina.pavelecini/EHI/fastp_reports/TF-2587-RF-1-B_S1_L001_fastp.html --json /labgenomaarea2/valentina.pavelecini/EHI/fastp_reports/TF-2587-RF-1-B_S1_L001_fastp.json --adapter_sequence AGATCGGAAGAGCACACGTCTGAACTCCAGTCA --adapter_sequence_r2 AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT
fastp v1.3.6, time used: 844 seconds
Finalizado: TF-2587-RF-1-B_S1_L001
Fim: Wed Sep  2 09:09:30 -03 2026

==========================================
Processando: TF-2587-RF-2-B_S2_L001
Início: Wed Sep  2 09:09:30 -03 2026
==========================================
Read1 before filtering:
total reads: 42723059
total bases: 6451181909
Q20 bases: 6335105148(98.2007%)
Q30 bases: 6137850356(95.143%)
Q40 bases: 0(0%)

Read2 before filtering:
total reads: 42723059
total bases: 6451181909
Q20 bases: 6258058716(97.0064%)
Q30 bases: 5978075705(92.6664%)
Q40 bases: 0(0%)

Read1 after filtering:
total reads: 41834992
total bases: 5937359191
Q20 bases: 5870570308(98.8751%)
Q30 bases: 5709384285(96.1603%)
Q40 bases: 0(0%)

Read2 after filtering:
total reads: 41834992
total bases: 5937233856
Q20 bases: 5834018888(98.2616%)
Q30 bases: 5600183995(94.3231%)
Q40 bases: 0(0%)

Filtering result:
reads passed filter: 83669984
reads failed due to low quality: 846650
reads failed due to too many N: 11762
reads failed due to too short: 865214
reads failed due to low complexity: 41700
reads failed due to adapter dimer: 10808
reads with adapter trimmed: 22628308
bases trimmed due to adapters: 801743789
reads with polyX in 3' end: 333342
bases trimmed in polyX tail: 6086987

Duplication rate: 48.5783%

Insert size peak (evaluated by paired-end reads): 151

JSON report: /labgenomaarea2/valentina.pavelecini/EHI/fastp_reports/TF-2587-RF-2-B_S2_L001_fastp.json
HTML report: /labgenomaarea2/valentina.pavelecini/EHI/fastp_reports/TF-2587-RF-2-B_S2_L001_fastp.html

fastp --in1 /labgenomaarea2/valentina.pavelecini/raw_data/TF-2587-RF-2-B_S2_L001_R1_001.fastq.gz --in2 /labgenomaarea2/valentina.pavelecini/raw_data/TF-2587-RF-2-B_S2_L001_R2_001.fastq.gz --out1 /labgenomaarea2/valentina.pavelecini/EHI/filtrados/TF-2587-RF-2-B_S2_L001_R1.fastq.gz --out2 /labgenomaarea2/valentina.pavelecini/EHI/filtrados/TF-2587-RF-2-B_S2_L001_R2.fastq.gz --trim_poly_g --trim_poly_x --low_complexity_filter --n_base_limit 5 --qualified_quality_phred 20 --length_required 60 --thread 2 --html /labgenomaarea2/valentina.pavelecini/EHI/fastp_reports/TF-2587-RF-2-B_S2_L001_fastp.html --json /labgenomaarea2/valentina.pavelecini/EHI/fastp_reports/TF-2587-RF-2-B_S2_L001_fastp.json --adapter_sequence AGATCGGAAGAGCACACGTCTGAACTCCAGTCA --adapter_sequence_r2 AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT
fastp v1.3.6, time used: 1328 seconds
Finalizado: TF-2587-RF-2-B_S2_L001
Fim: Wed Sep  2 09:31:38 -03 2026

==========================================
Processando: TF-2587-RF-4-B_S3_L001
Início: Wed Sep  2 09:31:38 -03 2026
==========================================
Read1 before filtering:
total reads: 10318813
total bases: 1558140763
Q20 bases: 1524124785(97.8169%)
Q30 bases: 1475318019(94.6845%)
Q40 bases: 0(0%)

Read2 before filtering:
total reads: 10318813
total bases: 1558140763
Q20 bases: 1506594561(96.6918%)
Q30 bases: 1436789946(92.2118%)
Q40 bases: 0(0%)

Read1 after filtering:
total reads: 9897059
total bases: 1370410315
Q20 bases: 1355701841(98.9267%)
Q30 bases: 1320333450(96.3458%)
Q40 bases: 0(0%)

Read2 after filtering:
total reads: 9897059
total bases: 1370391929
Q20 bases: 1348468879(98.4002%)
Q30 bases: 1297633798(94.6907%)
Q40 bases: 0(0%)

Filtering result:
reads passed filter: 19794118
reads failed due to low quality: 200108
reads failed due to too many N: 2738
reads failed due to too short: 625134
reads failed due to low complexity: 9930
reads failed due to adapter dimer: 5598
reads with adapter trimmed: 6910285
bases trimmed due to adapters: 258719439
reads with polyX in 3' end: 72472
bases trimmed in polyX tail: 1395069

Duplication rate: 46.7192%

Insert size peak (evaluated by paired-end reads): 40

JSON report: /labgenomaarea2/valentina.pavelecini/EHI/fastp_reports/TF-2587-RF-4-B_S3_L001_fastp.json
HTML report: /labgenomaarea2/valentina.pavelecini/EHI/fastp_reports/TF-2587-RF-4-B_S3_L001_fastp.html

fastp --in1 /labgenomaarea2/valentina.pavelecini/raw_data/TF-2587-RF-4-B_S3_L001_R1_001.fastq.gz --in2 /labgenomaarea2/valentina.pavelecini/raw_data/TF-2587-RF-4-B_S3_L001_R2_001.fastq.gz --out1 /labgenomaarea2/valentina.pavelecini/EHI/filtrados/TF-2587-RF-4-B_S3_L001_R1.fastq.gz --out2 /labgenomaarea2/valentina.pavelecini/EHI/filtrados/TF-2587-RF-4-B_S3_L001_R2.fastq.gz --trim_poly_g --trim_poly_x --low_complexity_filter --n_base_limit 5 --qualified_quality_phred 20 --length_required 60 --thread 2 --html /labgenomaarea2/valentina.pavelecini/EHI/fastp_reports/TF-2587-RF-4-B_S3_L001_fastp.html --json /labgenomaarea2/valentina.pavelecini/EHI/fastp_reports/TF-2587-RF-4-B_S3_L001_fastp.json --adapter_sequence AGATCGGAAGAGCACACGTCTGAACTCCAGTCA --adapter_sequence_r2 AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT
fastp v1.3.6, time used: 305 seconds
Finalizado: TF-2587-RF-4-B_S3_L001
Fim: Wed Sep  2 09:36:43 -03 2026

==========================================
Processando: TF-2587-RF-5-B_S4_L001
Início: Wed Sep  2 09:36:43 -03 2026
==========================================
Read1 before filtering:
total reads: 25842990
total bases: 3902291490
Q20 bases: 3823251041(97.9745%)
Q30 bases: 3702119866(94.8704%)
Q40 bases: 0(0%)

Read2 before filtering:
total reads: 25842990
total bases: 3902291490
Q20 bases: 3774302904(96.7202%)
Q30 bases: 3609168137(92.4884%)
Q40 bases: 0(0%)

Read1 after filtering:
total reads: 25206565
total bases: 3599243529
Q20 bases: 3555169366(98.7755%)
Q30 bases: 3456327177(96.0293%)
Q40 bases: 0(0%)

Read2 after filtering:
total reads: 25206565
total bases: 3599027607
Q20 bases: 3535995165(98.2486%)
Q30 bases: 3398878324(94.4388%)
Q40 bases: 0(0%)

Filtering result:
reads passed filter: 50413130
reads failed due to low quality: 736940
reads failed due to too many N: 6974
reads failed due to too short: 499956
reads failed due to low complexity: 23826
reads failed due to adapter dimer: 5154
reads with adapter trimmed: 12814364
bases trimmed due to adapters: 428453030
reads with polyX in 3' end: 225747
bases trimmed in polyX tail: 4285570

Duplication rate: 26.1427%

Insert size peak (evaluated by paired-end reads): 151

JSON report: /labgenomaarea2/valentina.pavelecini/EHI/fastp_reports/TF-2587-RF-5-B_S4_L001_fastp.json
HTML report: /labgenomaarea2/valentina.pavelecini/EHI/fastp_reports/TF-2587-RF-5-B_S4_L001_fastp.html

fastp --in1 /labgenomaarea2/valentina.pavelecini/raw_data/TF-2587-RF-5-B_S4_L001_R1_001.fastq.gz --in2 /labgenomaarea2/valentina.pavelecini/raw_data/TF-2587-RF-5-B_S4_L001_R2_001.fastq.gz --out1 /labgenomaarea2/valentina.pavelecini/EHI/filtrados/TF-2587-RF-5-B_S4_L001_R1.fastq.gz --out2 /labgenomaarea2/valentina.pavelecini/EHI/filtrados/TF-2587-RF-5-B_S4_L001_R2.fastq.gz --trim_poly_g --trim_poly_x --low_complexity_filter --n_base_limit 5 --qualified_quality_phred 20 --length_required 60 --thread 2 --html /labgenomaarea2/valentina.pavelecini/EHI/fastp_reports/TF-2587-RF-5-B_S4_L001_fastp.html --json /labgenomaarea2/valentina.pavelecini/EHI/fastp_reports/TF-2587-RF-5-B_S4_L001_fastp.json --adapter_sequence AGATCGGAAGAGCACACGTCTGAACTCCAGTCA --adapter_sequence_r2 AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT
fastp v1.3.6, time used: 807 seconds
Finalizado: TF-2587-RF-5-B_S4_L001
Fim: Wed Sep  2 09:50:10 -03 2026

==========================================
TODAS AS 5 AMOSTRAS FORAM PROCESSADAS
Fim: Wed Sep  2 09:50:10 -03 2026
==========================================
```
Êxito.

# Próxima etapa: Avaliação da complexidade taxonômica com Nonpareil

```
nonpareil \
    -s {input.non_host_r1} \
    -f fastq \
    -T kmer \
    -t {threads} \
    -b {wildcards.sample}

#Script to extract nonpareil values of interest
Rscript {config[codedir]}/scripts/nonpareil_table.R {output.npo} {output.npstats}
```

OBSERVAÇÃO: Pularemos completamente a etapa da pipeline do EHI de separar dados do hospedeiro, afinal estamos trabalhando com amostras de água, sem um hospedeiro conhecido específico.  

Começaremos instalando o nonparail com ```conda install -c bioconda nonpareil```. Depois, criamos um diretório chamado ```nonpareil``` com ```mkdir nonpareil```, onde irão os arquivos de saída.  

Iremos fazer o primeiro teste com o arquivo ```TF-2587-PM-1-A_S5_L001_R1.fastq.gz```, o mesmo que utilizamos para teste na primeira etapa, porém filtrado. Depois, automatizaremos.

```
nonpareil \
    -s /labgenomaarea2/valentina.pavelecini/EHI/filtrados/TF-2587-PM-1-A_S5_L001_R1.fastq.gz \
    -f fastq \
    -T kmer \
    -t 2 \
    -b TF-2587-PM-1-A_S5_L001
```
Obs: este código está sendo executado em ```/labgenomaarea2/valentina.pavelecini/EHI/nonpareil```, pois é onde quero que fiquem os arquivo de saída.  
Retornou erro ```Fatal error: Segmentation fault (core dumped)``` porque coloquei o nome errado, é ```TF-2587-PM-1-A_R1.fastq.gz```

```
nonpareil \
    -s /labgenomaarea2/valentina.pavelecini/EHI/filtrados/TF-2587-PM-1-A_R1.fastq.gz \
    -f fastq \
    -T kmer \
    -t 2 \
    -b TF-2587-PM-1-A_S5_L001
```
Êxito:
```
Nonpareil v3.5.5
 [      0.4]   The file /labgenomaarea2/valentina.pavelecini/EHI/filtrados/TF-2587-PM-1-A_R1.fastq.gz.enve-tmp.500452 was created
 [      0.4]  Reading /labgenomaarea2/valentina.pavelecini/EHI/filtrados/TF-2587-PM-1-A_R1.fastq.gz.enve-tmp.500452
 [      0.4]   Picking 10000 random sequences
 [      0.4]   Counting kmers
 [      2.2]  Read file with 6442594 sequences
 [      2.2]  Average read length is 141.993772bp
 [      2.2]  Sub-sampling library
 [      2.4]  Evaluating consistency
 [      2.4]  Everything seems correct
```

_______________________________________________________

Agora vamos automatizar para as outras 5 amostras. Começamos criando o arquivo .sh com ```nano nonpareil.sh``` e criando o comando:
```
#!/bin/bash
set -e

FILTRADOS="/labgenomaarea2/valentina.pavelecini/EHI/filtrados"
OUT="/labgenomaarea2/valentina.pavelecini/EHI/nonpareil"

mkdir -p "$OUT"

THREADS=2

samples=(
    "TF-2587-PM-5-A_S7_L001"
    "TF-2587-RF-1-B_S1_L001"
    "TF-2587-RF-2-B_S2_L001"
    "TF-2587-RF-4-B_S3_L001"
    "TF-2587-RF-5-B_S4_L001"
)

for sample in "${samples[@]}"; do

    echo "=========================================="
    echo "Processando: $sample"
    echo "Início: $(date)"
    echo "=========================================="

    nonpareil \
        -s "$FILTRADOS/${sample}_R1.fastq.gz" \
        -f fastq \
        -T kmer \
        -t "$THREADS" \
        -b "$OUT/$sample"

    echo "Finalizado: $sample"
    echo "Fim: $(date)"
    echo ""

done

echo "=========================================="
echo "TODAS AS 5 AMOSTRAS FORAM PROCESSADAS"
echo "Fim: $(date)"
echo "=========================================="
```

E iniciando com ```bash nonpareil.sh```:

```
==========================================
Processando: TF-2587-PM-5-A_S7_L001
Início: Wed Sep  2 10:42:02 -03 2026
==========================================
Nonpareil v3.5.5
 [      0.6]   The file /labgenomaarea2/valentina.pavelecini/EHI/filtrados/TF-2587-PM-5-A_S7_L001_R1.fastq.gz.enve-tmp.500778 was created
 [      0.6]  Reading /labgenomaarea2/valentina.pavelecini/EHI/filtrados/TF-2587-PM-5-A_S7_L001_R1.fastq.gz.enve-tmp.500778
 [      0.6]   Picking 10000 random sequences
 [      0.6]   Counting kmers
 [      3.4]  Read file with 9798845 sequences
 [      3.4]  Average read length is 144.252272bp
 [      3.4]  Sub-sampling library
 [      3.7]  Evaluating consistency
 [      3.7]  Everything seems correct
Finalizado: TF-2587-PM-5-A_S7_L001
Fim: Wed Sep  2 10:46:05 -03 2026

==========================================
Processando: TF-2587-RF-1-B_S1_L001
Início: Wed Sep  2 10:46:05 -03 2026
==========================================
Nonpareil v3.5.5
 [      1.7]   The file /labgenomaarea2/valentina.pavelecini/EHI/filtrados/TF-2587-RF-1-B_S1_L001_R1.fastq.gz.enve-tmp.501007 was created
 [      1.7]  Reading /labgenomaarea2/valentina.pavelecini/EHI/filtrados/TF-2587-RF-1-B_S1_L001_R1.fastq.gz.enve-tmp.501007
 [      1.7]   Picking 10000 random sequences
 [      1.7]   Counting kmers
 [      9.1]  Read file with 26644982 sequences
 [      9.1]  Average read length is 143.370599bp
 [      9.1]  Sub-sampling library
 [      9.4]  Evaluating consistency
 [      9.4]  Everything seems correct
Finalizado: TF-2587-RF-1-B_S1_L001
Fim: Wed Sep  2 10:56:29 -03 2026

==========================================
Processando: TF-2587-RF-2-B_S2_L001
Início: Wed Sep  2 10:56:29 -03 2026
==========================================
Nonpareil v3.5.5
 [      2.5]   The file /labgenomaarea2/valentina.pavelecini/EHI/filtrados/TF-2587-RF-2-B_S2_L001_R1.fastq.gz.enve-tmp.501362 was created
 [      2.5]  Reading /labgenomaarea2/valentina.pavelecini/EHI/filtrados/TF-2587-RF-2-B_S2_L001_R1.fastq.gz.enve-tmp.501362
 [      2.5]   Picking 10000 random sequences
 [      2.5]   Counting kmers
 [     14.5]  Read file with 41834992 sequences
 [     14.5]  Average read length is 141.923278bp
 [     14.5]  Sub-sampling library
 [     14.7]  Evaluating consistency
 [     14.7]  Everything seems correct
Finalizado: TF-2587-RF-2-B_S2_L001
Fim: Wed Sep  2 11:12:55 -03 2026

==========================================
Processando: TF-2587-RF-4-B_S3_L001
Início: Wed Sep  2 11:12:55 -03 2026
==========================================
Nonpareil v3.5.5
 [      0.6]   The file /labgenomaarea2/valentina.pavelecini/EHI/filtrados/TF-2587-RF-4-B_S3_L001_R1.fastq.gz.enve-tmp.502151 was created
 [      0.6]  Reading /labgenomaarea2/valentina.pavelecini/EHI/filtrados/TF-2587-RF-4-B_S3_L001_R1.fastq.gz.enve-tmp.502151
 [      0.6]   Picking 10000 random sequences
 [      0.6]   Counting kmers
 [      3.3]  Read file with 9897059 sequences
 [      3.3]  Average read length is 138.466419bp
 [      3.3]  Sub-sampling library
 [      3.5]  Evaluating consistency
 [      3.5]  Everything seems correct
Finalizado: TF-2587-RF-4-B_S3_L001
Fim: Wed Sep  2 11:16:48 -03 2026

==========================================
Processando: TF-2587-RF-5-B_S4_L001
Início: Wed Sep  2 11:16:48 -03 2026
==========================================
Nonpareil v3.5.5
 [      1.5]   The file /labgenomaarea2/valentina.pavelecini/EHI/filtrados/TF-2587-RF-5-B_S4_L001_R1.fastq.gz.enve-tmp.502341 was created
 [      1.5]  Reading /labgenomaarea2/valentina.pavelecini/EHI/filtrados/TF-2587-RF-5-B_S4_L001_R1.fastq.gz.enve-tmp.502341
 [      1.5]   Picking 10000 random sequences
 [      1.5]   Counting kmers
 [      8.6]  Read file with 25206565 sequences
 [      8.6]  Average read length is 142.789925bp
 [      8.6]  Sub-sampling library
 [      8.8]  Evaluating consistency
 [      8.8]  Everything seems correct
Finalizado: TF-2587-RF-5-B_S4_L001
Fim: Wed Sep  2 11:26:38 -03 2026

==========================================
TODAS AS 5 AMOSTRAS FORAM PROCESSADAS
Fim: Wed Sep  2 11:26:38 -03 2026
==========================================
```

## 11/09/2026

A documentação disponível no site da Earth Hologenome Initiative apresenta uma etapa adicional após a execução do Nonpareil, na qual o script nonpareil_table.R é utilizado para extrair valores de interesse dos arquivos .npo e gerar arquivos .npstats:
```
#Script to extract nonpareil values of interest
Rscript {config[codedir]}/scripts/nonpareil_table.R {output.npo} {output.npstats}
```
Entretanto, como indicado após clonarmos o repositório mais recente do EHI, essa etapa não está presente na versão atual do 1_Preprocess_QC.snakefile que estamos utilizando.   
Na versão atual do workflow, os arquivos .npo gerados pelo Nonpareil são utilizados diretamente pela regra de geração do relatório, que cria o arquivo nonpareil_metadata.tsv a partir desses resultados. Portanto, não executaremos a etapa nonpareil_table.R descrita na página do site, pois ela não faz parte da versão do workflow que estamos reproduzindo.

Desta forma, a etapa de Avaliação da complexidade taxonômica com Nonpareil está completa.


# Próxima etapa: Avaliação da fração procariótica

Esta etapa avaliará a proporção, diversidade, e atividade de bactérias e archeas através de diferentes amostras ambientais. Essa etapa incluir duas análises diferentes:
```
#Run singlem pipe
singlem pipe \
    -1 {input.non_host_r1} \
    -2 {input.non_host_r2} \
    --otu-table {params.pipe_uncompressed} \
    --taxonomic-profile {output.condense} \
    --threads {threads}
```
Identifica/classifica marcadores taxonômicos e produz um perfil taxonômico. Ou seja, a abundância relativa dos microrganismos presentes na amostra ambiental ("Quem está lá?" e "Em qual quantidade?")

```
#Run singlem read_fraction
singlem read_fraction \
    -1 {input.non_host_r1} \
    -2 {input.non_host_r2} \
    --input-profile {output.condense} \
    --output-tsv {output.read_fraction} \
    --output-per-taxon-read-fractions {params.read_fraction_taxa}
```
Estima a fração de reads atribuída a cada táxon.   

___________________

Vamos começar criando um diretório específico com ```mkdir SingleM```, e então instalando o SingleM com ```conda install -c conda-forge -c bioconda --strict-channel-priority singlem```, em que:
- ```-c conda-forge```: indica o canal conda-forge em que está o pacote singlem
- ```-c bioconda```: indica o canal bioconda em que está o pacote singlem
- ```--strict-channel-priority```: evita que o Conda misture versões de pacotes dos canais diferentes de maneira desnecessária
- ```singlem```: pacote desejado


Com o SingleM instalado, vamos primeiro produzir o perfil taxonômico:
```
singlem pipe \
    -1 /labgenomaarea2/valentina.pavelecini/EHI/filtrados/TF-2587-PM-1-A_R1.fastq.gz \
    -2 /labgenomaarea2/valentina.pavelecini/EHI/filtrados/TF-2587-PM-1-A_R2.fastq.gz \
    --otu-table /labgenomaarea2/valentina.pavelecini/EHI/SingleM/PM-1-A_otu_table.tsv \
    --taxonomic-profile /labgenomaarea2/valentina.pavelecini/EHI/SingleM/PM-1-A_taxonomic_profile.tsv \
    --threads 2
```

Erro:
```
(/labgenomaarea2/valentina.pavelecini/conda_envs/EHI) valentina.pavelecini@pantanal:/labgenomaarea2/valentina.pavelecini/EHI/SingleM$ singlem pipe \
>     -1 /labgenomaarea2/valentina.pavelecini/EHI/filtrados/TF-2587-PM-1-A_R1.fastq.gz \
>     -2 /labgenomaarea2/valentina.pavelecini/EHI/filtrados/TF-2587-PM-1-A_R2.fastq.gz \
>     --otu-table /labgenomaarea2/valentina.pavelecini/EHI/SingleM/PM-1-A_otu_table.tsv \
>     --taxonomic-profile /labgenomaarea2/valentina.pavelecini/EHI/SingleM/PM-1-A_taxonomic_profile.tsv \
>     --threads 2
2026/09/11 10:00:47 AM INFO: SingleM v0.21.4
Traceback (most recent call last):
  File "/labgenomaarea2/valentina.pavelecini/conda_envs/EHI/bin/singlem", line 8, in <module>
    sys.exit(main())
             ^^^^^^
  File "/labgenomaarea2/valentina.pavelecini/conda_envs/EHI/lib/python3.12/site-packages/singlem/main.py", line 780, in main
    singlem.pipe.SearchPipe().run(
  File "/labgenomaarea2/valentina.pavelecini/conda_envs/EHI/lib/python3.12/site-packages/singlem/pipe.py", line 67, in run
    metapackage = self._parse_packages_or_metapackage(**kwargs)
                  ^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^
  File "/labgenomaarea2/valentina.pavelecini/conda_envs/EHI/lib/python3.12/site-packages/singlem/pipe.py", line 117, in _parse_packages_or_metapackage
    return Metapackage.acquire_default()
           ^^^^^^^^^^^^^^^^^^^^^^^^^^^^^
  File "/labgenomaarea2/valentina.pavelecini/conda_envs/EHI/lib/python3.12/site-packages/singlem/metapackage.py", line 156, in acquire_default
    backpack = Metapackage.acquire_default_backpack()
               ^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^
  File "/labgenomaarea2/valentina.pavelecini/conda_envs/EHI/lib/python3.12/site-packages/singlem/metapackage.py", line 113, in acquire_default_backpack
    raise Exception("The {} environment variable, which points to the default data directory, is not set. To download the default SingleM metapackage, use 'singlem data'. The metapackage can also be downloaded manually from https://doi.org/{}".format(DATA_ENVIRONMENT_VARIABLE, DATA_DOI))
Exception: The SINGLEM_METAPACKAGE_PATH environment variable, which points to the default data directory, is not set. To download the default SingleM metapackage, use 'singlem data'. The metapackage can also be downloaded manually from https://doi.org/10.5281/zenodo.5739611
```

Não temos o metapackage, ou seja, o banco de referência para o SingleM analisar os reads. Começaremos criando uma pasta com ```mkdir metapackage```. O SingleM 0.21.4 possui uma função própria para baixar o metapackage padrão, então usaremos ela:
```
singlem data \
    --output-directory /labgenomaarea2/valentina.pavelecini/EHI/SingleM/metapackage
```
Output:
```
2026/09/11 10:33:51 AM INFO: Extracting files from archive...
2026/09/11 10:39:01 AM INFO: Verifying version and checksums...
2026/09/11 10:40:54 AM INFO: Verification success.
2026/09/11 10:40:54 AM INFO: Finished downloading data
2026/09/11 10:40:54 AM INFO: The environment variable SINGLEM_METAPACKAGE_PATH can now be set to /labgenomaarea2/valentina.pavelecini/EHI/SingleM/metapackage
2026/09/11 10:40:54 AM INFO: For instance, the following can be included in your .bashrc (requires logout and login after inclusion):
2026/09/11 10:40:54 AM INFO: export SINGLEM_METAPACKAGE_PATH='/labgenomaarea2/valentina.pavelecini/EHI/SingleM/metapackage/S6.5.0.GTDB_r232.metapackage_20260319.smpkg.zb'
```

Feito isso, definiremos a variável de ambiente "SINGLEM_METAPACKAGE_PATH" como indicado pelo próprio SingleM na mensagem após a instalação
```
export SINGLEM_METAPACKAGE_PATH='/labgenomaarea2/valentina.pavelecini/EHI/SingleM/metapackage/S6.5.0.GTDB_r232.metapackage_20260319.smpkg.zb'
```
_NOTA: a variável precisa ser definida em toda sessão. Ou seja, toda vez que deslogar do LAD e logar de novo, esse comando precisa ser rodado novamente._

E então tentaremos produzir o perfil taxonômico de novo:
```
singlem pipe \
    -1 /labgenomaarea2/valentina.pavelecini/EHI/filtrados/TF-2587-PM-1-A_R1.fastq.gz \
    -2 /labgenomaarea2/valentina.pavelecini/EHI/filtrados/TF-2587-PM-1-A_R2.fastq.gz \
    --otu-table /labgenomaarea2/valentina.pavelecini/EHI/SingleM/PM-1-A_otu_table.tsv \
    --taxonomic-profile /labgenomaarea2/valentina.pavelecini/EHI/SingleM/PM-1-A_taxonomic_profile.tsv \
    --threads 2
```

_____________________________

## 18/09/2026

Output do SingleM Pipe:
```
2026/09/18 09:03:18 AM INFO: SingleM v0.21.4
2026/09/18 09:03:18 AM INFO: Retrieval successful. Location of backpack is: /labgenomaarea2/valentina.pavelecini/EHI/SingleM/metapackage/S6.5.0.GTDB_r232.metapackage_20260319.smpkg.zb
2026/09/18 09:03:19 AM INFO: Loaded 59 SingleM packages
2026/09/18 09:03:25 AM INFO: Using as input 1 different pairs of sequence files e.g. /labgenomaarea2/valentina.pavelecini/EHI/filtrados/TF-2587-PM-1-A_R1.fastq.gz & /labgenomaarea2/valentina.pavelecini/EHI/filtrados/TF-2587-PM-1-A_R2.fastq.gz
2026/09/18 09:03:25 AM INFO: DIAMOND version: diamond version 2.2.6
2026/09/18 09:03:25 AM INFO: Filtering sequence files through DIAMOND blastx
2026/09/18 09:03:25 AM INFO: Filtering TF-2587-PM-1-A_R1.fastq.gz
2026/09/18 09:11:55 AM INFO: Found 27634 hits for TF-2587-PM-1-A_R1.fastq.gz
2026/09/18 09:11:55 AM INFO: Filtering TF-2587-PM-1-A_R2.fastq.gz
2026/09/18 09:20:20 AM INFO: Found 27544 hits for TF-2587-PM-1-A_R2.fastq.gz
2026/09/18 09:20:20 AM INFO: Finished DIAMOND prefilter phase
2026/09/18 09:20:20 AM INFO: Assigning sequences to SingleM packages with DIAMOND ..
2026/09/18 09:20:21 AM INFO: Extracting reads from 1 sample(s) across 59 package(s) using 2 thread(s)
Extracting reads: 100%|█████████████████████████████████████████████████████████| 59/59 [00:59<00:00,  1.01s/sample×pkg]
2026/09/18 09:21:21 AM INFO: After read extraction, 26645 sequence(s) remain
2026/09/18 09:21:21 AM INFO: Running taxonomic assignment ..
2026/09/18 09:21:21 AM INFO: Assigning taxonomy by singlem query ..
Querying taxonomy: 100%|█████████████████████████████████████████████████████████| 5419/5419 [01:49<00:00, 49.45 seqs/s]
2026/09/18 09:23:11 AM INFO: Finished running singlem query-based taxonomic assignment, now running diamond using 2 thread(s) ..
2026/09/18 09:23:11 AM INFO: Assigning taxonomy with DIAMOND blastx to 7750 OTUs (The 81.6% that were not assigned by smafa) ..
DIAMOND taxonomy: 100%|████████████████████████████████████████████████████████████| 118/118 [35:45<00:00, 18.18s/chunk]
2026/09/18 09:58:57 AM INFO: Finished running taxonomic assignment
2026/09/18 09:59:58 AM INFO: Finished
2026/09/18 09:59:58 AM INFO: Writing /labgenomaarea2/valentina.pavelecini/EHI/SingleM/PM-1-A_otu_table.tsv
2026/09/18 09:59:58 AM INFO: Writing taxonomic profile to /labgenomaarea2/valentina.pavelecini/EHI/SingleM/PM-1-A_taxonomic_profile.tsv
2026/09/18 09:59:58 AM INFO: Using minimum taxon coverage of 0.35
2026/09/18 09:59:58 AM INFO: Removing off-target OTUs from TF-2587-PM-1-A_R1
2026/09/18 09:59:58 AM INFO: Found 12555.54 assigned and 0.00 unassigned OTU coverage units
2026/09/18 09:59:58 AM INFO: After removing off-target OTUs, found 10763.80 assigned and 0.00 unassigned OTU coverage units
2026/09/18 09:59:58 AM INFO: Total OTU coverage by query: 2100.4268488180187
2026/09/18 09:59:58 AM INFO: Total OTU coverage by diamond: 8663.371088033391
2026/09/18 09:59:58 AM INFO: Applying species-wise expectation maximization algorithm to OTU table
2026/09/18 09:59:58 AM INFO: Found 2 species uniquely hitting >= 10 marker genes
2026/09/18 10:00:00 AM INFO: Species-wise EM converged in 55 steps
2026/09/18 10:00:00 AM INFO: Gathering equivalence classes
2026/09/18 10:00:00 AM INFO: Demultiplexing OTU table
2026/09/18 10:00:01 AM INFO: Finished expectation maximization
2026/09/18 10:00:01 AM INFO: Converting DIAMOND IDs to taxons
2026/09/18 10:00:36 AM INFO: Converted 3718 Diamond-assigned OTU taxon_ids to taxon strings
2026/09/18 10:00:36 AM INFO: Applying genus-wise expectation maximization algorithm to OTU table
2026/09/18 10:00:39 AM INFO: Genus-wise EM converged in 50 steps
2026/09/18 10:00:39 AM INFO: Gathering equivalence classes
2026/09/18 10:00:39 AM INFO: Demultiplexing OTU table
2026/09/18 10:00:40 AM INFO: Finished genus expectation maximization
2026/09/18 10:00:40 AM INFO: Total profile coverage after condense domain to species: 298.77297293837285
2026/09/18 10:00:40 AM INFO: Total profile coverage after push down: 298.7729729383729
2026/09/18 10:00:40 AM INFO: Taxonomic level coverage:
2026/09/18 10:00:40 AM INFO: kingdom:   6.09%   2 taxons
2026/09/18 10:00:40 AM INFO: phylum:    5.86%   20 taxons
2026/09/18 10:00:40 AM INFO: class:     15.77%  37 taxons
2026/09/18 10:00:40 AM INFO: order:     16.47%  57 taxons
2026/09/18 10:00:40 AM INFO: family:    21.72%  66 taxons
2026/09/18 10:00:40 AM INFO: genus:     31.74%  51 taxons
2026/09/18 10:00:40 AM INFO: species:   2.35%   7 taxons
2026/09/18 10:00:40 AM INFO: Finished condense
```

Como a análise do SingleM é demorada (~1h), não iremos criar um bash para rodar todas as amostras de uma vez só, e sim rodar cada uma manualmente:

Já fizemos PM-1-A

### PM-5-A
```
singlem pipe \
    -1 /labgenomaarea2/valentina.pavelecini/EHI/filtrados/TF-2587-PM-5-A_S7_L001_R1.fastq.gz \
    -2 /labgenomaarea2/valentina.pavelecini/EHI/filtrados/TF-2587-PM-5-A_S7_L001_R2.fastq.gz \
    --otu-table /labgenomaarea2/valentina.pavelecini/EHI/SingleM/PM-5-A_otu_table.tsv \
    --taxonomic-profile /labgenomaarea2/valentina.pavelecini/EHI/SingleM/PM-5-A_taxonomic_profile.tsv \
    --threads 2
```

Output:
```
2026/09/18 10:23:11 AM INFO: SingleM v0.21.4
2026/09/18 10:23:11 AM INFO: Retrieval successful. Location of backpack is: /labgenomaarea2/valentina.pavelecini/EHI/SingleM/metapackage/S6.5.0.GTDB_r232.metapackage_20260319.smpkg.zb
2026/09/18 10:23:12 AM INFO: Loaded 59 SingleM packages
2026/09/18 10:23:18 AM INFO: Using as input 1 different pairs of sequence files e.g. /labgenomaarea2/valentina.pavelecini/EHI/filtrados/TF-2587-PM-5-A_S7_L001_R1.fastq.gz & /labgenomaarea2/valentina.pavelecini/EHI/filtrados/TF-2587-PM-5-A_S7_L001_R2.fastq.gz
2026/09/18 10:23:18 AM INFO: DIAMOND version: diamond version 2.2.6
2026/09/18 10:23:18 AM INFO: Filtering sequence files through DIAMOND blastx
2026/09/18 10:23:18 AM INFO: Filtering TF-2587-PM-5-A_S7_L001_R1.fastq.gz
2026/09/18 10:36:23 AM INFO: Found 38396 hits for TF-2587-PM-5-A_S7_L001_R1.fastq.gzHI/SingleM/metapackage
2026/09/18 10:36:24 AM INFO: Filtering TF-2587-PM-5-A_S7_L001_R2.fastq.gz
2026/09/18 10:49:22 AM INFO: Found 37997 hits for TF-2587-PM-5-A_S7_L001_R2.fastq.gz
2026/09/18 10:49:22 AM INFO: Finished DIAMOND prefilter phase
2026/09/18 10:49:22 AM INFO: Assigning sequences to SingleM packages with DIAMOND ..
2026/09/18 10:49:23 AM INFO: Extracting reads from 1 sample(s) across 59 package(s) using 2 thread(s)
Extracting reads: 100%|█████████████████████████████████████████████████████████████████████████████████████| 59/59 [01:13<00:00,  1.24s/sample×pkg]
2026/09/18 10:50:37 AM INFO: After read extraction, 35425 sequence(s) remain
2026/09/18 10:50:37 AM INFO: Running taxonomic assignment ..
2026/09/18 10:50:37 AM INFO: Assigning taxonomy by singlem query ..
Querying taxonomy: 100%|█████████████████████████████████████████████████████████████████████████████████████| 4450/4450 [01:37<00:00, 45.78 seqs/s]
2026/09/18 10:52:15 AM INFO: Finished running singlem query-based taxonomic assignment, now running diamond using 2 thread(s) ..
2026/09/18 10:52:15 AM INFO: Assigning taxonomy with DIAMOND blastx to 9745 OTUs (The 76.1% that were not assigned by smafa) ..
DIAMOND taxonomy: 100%|████████████████████████████████████████████████████████████████████████████████████████| 118/118 [45:06<00:00, 22.94s/chunk]
2026/09/18 11:37:22 AM INFO: Finished running taxonomic assignment
2026/09/18 11:38:27 AM INFO: Finished
2026/09/18 11:38:27 AM INFO: Writing /labgenomaarea2/valentina.pavelecini/EHI/SingleM/PM-5-A_otu_table.tsv
2026/09/18 11:38:27 AM INFO: Writing taxonomic profile to /labgenomaarea2/valentina.pavelecini/EHI/SingleM/PM-5-A_taxonomic_profile.tsv
2026/09/18 11:38:27 AM INFO: Using minimum taxon coverage of 0.35
2026/09/18 11:38:27 AM INFO: Removing off-target OTUs from TF-2587-PM-5-A_S7_L001_R1
2026/09/18 11:38:27 AM INFO: Found 17498.27 assigned and 0.00 unassigned OTU coverage units
2026/09/18 11:38:27 AM INFO: After removing off-target OTUs, found 14662.68 assigned and 0.00 unassigned OTU coverage units
2026/09/18 11:38:27 AM INFO: Total OTU coverage by query: 3853.890936463486
2026/09/18 11:38:27 AM INFO: Total OTU coverage by diamond: 10808.791954260652
2026/09/18 11:38:27 AM INFO: Applying species-wise expectation maximization algorithm to OTU table
2026/09/18 11:38:27 AM INFO: Found 3 species uniquely hitting >= 10 marker genes
2026/09/18 11:38:28 AM INFO: Species-wise EM converged in 63 steps
2026/09/18 11:38:28 AM INFO: Gathering equivalence classes
2026/09/18 11:38:28 AM INFO: Demultiplexing OTU table
2026/09/18 11:38:29 AM INFO: Finished expectation maximization
2026/09/18 11:38:29 AM INFO: Converting DIAMOND IDs to taxons
2026/09/18 11:39:01 AM INFO: Converted 2911 Diamond-assigned OTU taxon_ids to taxon strings
2026/09/18 11:39:01 AM INFO: Applying genus-wise expectation maximization algorithm to OTU table
2026/09/18 11:39:04 AM INFO: Genus-wise EM converged in 59 steps
2026/09/18 11:39:04 AM INFO: Gathering equivalence classes
2026/09/18 11:39:04 AM INFO: Demultiplexing OTU table
2026/09/18 11:39:04 AM INFO: Finished genus expectation maximization
2026/09/18 11:39:04 AM INFO: Total profile coverage after condense domain to species: 408.681532696004
2026/09/18 11:39:04 AM INFO: Total profile coverage after push down: 408.68153269600407
2026/09/18 11:39:04 AM INFO: Taxonomic level coverage:
2026/09/18 11:39:04 AM INFO: kingdom:   6.78%   2 taxons
2026/09/18 11:39:04 AM INFO: phylum:    5.67%   19 taxons
2026/09/18 11:39:04 AM INFO: class:     12.14%  32 taxons
2026/09/18 11:39:04 AM INFO: order:     11.61%  41 taxons
2026/09/18 11:39:04 AM INFO: family:    13.33%  51 taxons
2026/09/18 11:39:04 AM INFO: genus:     44.03%  51 taxons
2026/09/18 11:39:04 AM INFO: species:   6.44%   12 taxons
2026/09/18 11:39:04 AM INFO: Finished condense
```


## 23/09/2026

Mudei um pouco a estratégia hoje: vou usar uma janela do tmux pra rodar as próximas amostras. O tmux é uma janela em que os processos nela continuam rodando mesmo que o computador desligue (tipo um job só que mais interativo). Comecei criando uma janela para essas análises do SingleM com ```tmux new -s SingleM-EHI```.  Defini os parâmetros dessa sessão com ```srun -N 2 -t 01:30:00 -n 8 --pty bash -i```, em que ```-N 2``` separa 2 máquinas pro processo, ```-t 01:30:00``` aloca essa sessão por 1 hora e meia, ```-n``` define o limite pra 8 threads (ao invés de 2), e ```--pty bash -i``` indica que esses parâmetros vão valer para qualquer comando realizado nessa janela na próxima 1h30. O objetivo é diminuir um pouco o tempo de análise. Além disso, pra iniciar cada processo, sempre lembremos de rodar ```export SINGLEM_METAPACKAGE_PATH='/labgenomaarea2/valentina.pavelecini/EHI/SingleM/metapackage/S6.5.0.GTDB_r232.metapackage_20260319.smpkg.zb'``` para cada nova sessão.


Além disso, vamos adicionar mais uma linha aos comandos seguintes: ```&> /labgenomaarea2/valentina.pavelecini/conda_envs/EHI/SingleM/outputs/output-XX-X.log```, que salva os outputs dos processos em um arquivo .log.

Por isso, os próximos comandos serão um pouco diferentes dos anteriores:


### RF-1-B
```
singlem pipe \
    -1 /labgenomaarea2/valentina.pavelecini/EHI/filtrados/TF-2587-RF-1-B_S1_L001_R1.fastq.gz \
    -2 /labgenomaarea2/valentina.pavelecini/EHI/filtrados/TF-2587-RF-1-B_S1_L001_R2.fastq.gz \
    --otu-table /labgenomaarea2/valentina.pavelecini/EHI/SingleM/RF-1-B_otu_table.tsv \
    --taxonomic-profile /labgenomaarea2/valentina.pavelecini/EHI/SingleM/RF-1-B_taxonomic_profile.tsv \
    --threads 2 \
    &> /labgenomaarea2/valentina.pavelecini/EHI/SingleM/outputs/output-RF-1.log
```

Output:
```
2026/09/25 08:35:23 AM INFO: SingleM v0.21.4
2026/09/25 08:35:23 AM INFO: Retrieval successful. Location of backpack is: /labgenomaarea2/valentina.pavelecini/EHI/SingleM/metapackage/S6.5.0.GTDB_r232.metapackage_20260319.smpkg.zb
2026/09/25 08:35:24 AM INFO: Loaded 59 SingleM packages
2026/09/25 08:35:29 AM INFO: Using as input 1 different pairs of sequence files e.g. /labgenomaarea2/valentina.pavelecini/EHI/filtrados/TF-2587-RF-1-B_S1_L001_R1.fastq.gz & /labgenomaarea2/valentina.pavelecini/EHI/filtrados/TF-2587-RF-1-B_S1_L001_R2.fastq.gz
2026/09/25 08:35:29 AM INFO: DIAMOND version: diamond version 2.2.6
2026/09/25 08:35:29 AM INFO: Filtering sequence files through DIAMOND blastx
2026/09/25 08:35:29 AM INFO: Filtering TF-2587-RF-1-B_S1_L001_R1.fastq.gz
2026/09/25 09:10:54 AM INFO: Found 101749 hits for TF-2587-RF-1-B_S1_L001_R1.fastq.gz
2026/09/25 09:10:55 AM INFO: Filtering TF-2587-RF-1-B_S1_L001_R2.fastq.gz
2026/09/25 09:46:07 AM INFO: Found 101149 hits for TF-2587-RF-1-B_S1_L001_R2.fastq.gz
2026/09/25 09:46:08 AM INFO: Finished DIAMOND prefilter phase
2026/09/25 09:46:08 AM INFO: Assigning sequences to SingleM packages with DIAMOND ..
2026/09/25 09:46:10 AM INFO: Extracting reads from 1 sample(s) across 59 package(s) using 2 thread(s)
Extracting reads: 100%|█████████████████████████████████████████████████████████| 59/59 [02:44<00:00,  2.78s/sample×pkg]
2026/09/25 09:48:56 AM INFO: After read extraction, 91500 sequence(s) remain
2026/09/25 09:48:56 AM INFO: Running taxonomic assignment ..
2026/09/25 09:48:56 AM INFO: Assigning taxonomy by singlem query ..
Querying taxonomy: 100%|███████████████████████████████████████████████████████| 10348/10348 [02:04<00:00, 82.94 seqs/s]
2026/09/25 09:51:02 AM INFO: Finished running singlem query-based taxonomic assignment, now running diamond using 2 thread(s) ..
2026/09/25 09:51:02 AM INFO: Assigning taxonomy with DIAMOND blastx to 26615 OTUs (The 79.4% that were not assigned by smafa) ..
DIAMOND taxonomy: 100%|██████████████████████████████████████████████████████████| 118/118 [2:09:12<00:00, 65.70s/chunk]
2026/09/25 12:00:16 PM INFO: Finished running taxonomic assignment
2026/09/25 12:01:57 PM INFO: Finished
2026/09/25 12:01:58 PM INFO: Writing /labgenomaarea2/valentina.pavelecini/EHI/SingleM/RF-1-B_otu_table.tsv
2026/09/25 12:01:58 PM INFO: Writing taxonomic profile to /labgenomaarea2/valentina.pavelecini/EHI/SingleM/RF-1-B_taxonomic_profile.tsv
2026/09/25 12:01:58 PM INFO: Using minimum taxon coverage of 0.35
2026/09/25 12:01:58 PM INFO: Removing off-target OTUs from TF-2587-RF-1-B_S1_L001_R1
2026/09/25 12:01:58 PM INFO: Found 45275.84 assigned and 0.00 unassigned OTU coverage units
2026/09/25 12:01:58 PM INFO: After removing off-target OTUs, found 38591.91 assigned and 0.00 unassigned OTU coverage units
2026/09/25 12:01:59 PM INFO: Total OTU coverage by query: 8280.254504643764
2026/09/25 12:01:59 PM INFO: Total OTU coverage by diamond: 30311.65820502048
2026/09/25 12:01:59 PM INFO: Applying species-wise expectation maximization algorithm to OTU table
2026/09/25 12:01:59 PM INFO: Found 1 species uniquely hitting >= 10 marker genes
2026/09/25 12:02:03 PM INFO: Species-wise EM converged in 86 steps
2026/09/25 12:02:03 PM INFO: Gathering equivalence classes
2026/09/25 12:02:03 PM INFO: Demultiplexing OTU table
2026/09/25 12:02:03 PM INFO: Finished expectation maximization
2026/09/25 12:02:03 PM INFO: Converting DIAMOND IDs to taxons
2026/09/25 12:02:50 PM INFO: Converted 7134 Diamond-assigned OTU taxon_ids to taxon strings
2026/09/25 12:02:50 PM INFO: Applying genus-wise expectation maximization algorithm to OTU table
2026/09/25 12:02:56 PM INFO: Genus-wise EM converged in 59 steps
2026/09/25 12:02:56 PM INFO: Gathering equivalence classes
2026/09/25 12:02:56 PM INFO: Demultiplexing OTU table
2026/09/25 12:02:57 PM INFO: Finished genus expectation maximization
2026/09/25 12:02:57 PM INFO: Total profile coverage after condense domain to species: 1076.3839064635652
2026/09/25 12:02:57 PM INFO: Total profile coverage after push down: 1076.3839064635658
2026/09/25 12:02:57 PM INFO: Taxonomic level coverage:
2026/09/25 12:02:57 PM INFO: kingdom:   3.07%   2 taxons
2026/09/25 12:02:57 PM INFO: phylum:    3.58%   22 taxons
2026/09/25 12:02:57 PM INFO: class:     8.07%   46 taxons
2026/09/25 12:02:57 PM INFO: order:     9.89%   76 taxons
2026/09/25 12:02:57 PM INFO: family:    17.28%  122 taxons
2026/09/25 12:02:57 PM INFO: genus:     50.00%  100 taxons
2026/09/25 12:02:57 PM INFO: species:   8.10%   16 taxons
2026/09/25 12:02:57 PM INFO: Finished condense
```

## 30/09/2026

Usar tmux não deu certo então azar. Voltando a fazer normal:


### RF-4-B
```
singlem pipe \
    -1 /labgenomaarea2/valentina.pavelecini/EHI/filtrados/TF-2587-RF-4-B_S3_L001_R1.fastq.gz \
    -2 /labgenomaarea2/valentina.pavelecini/EHI/filtrados/TF-2587-RF-4-B_S3_L001_R2.fastq.gz \
    --otu-table /labgenomaarea2/valentina.pavelecini/EHI/SingleM/RF-4-B_otu_table.tsv \
    --taxonomic-profile /labgenomaarea2/valentina.pavelecini/EHI/SingleM/RF-4-B_taxonomic_profile.tsv \
    --threads 2
```
Output:
```
2026/09/30 08:46:40 AM INFO: SingleM v0.21.4
2026/09/30 08:46:40 AM INFO: Retrieval successful. Location of backpack is: /labgenomaarea2/valentina.pavelecini/EHI/SingleM/metapackage/S6.5.0.GTDB_r232.metapackage_20260319.smpkg.zb
2026/09/30 08:46:41 AM INFO: Loaded 59 SingleM packages
2026/09/30 08:46:46 AM INFO: Using as input 1 different pairs of sequence files e.g. /labgenomaarea2/valentina.pavelecini/EHI/filtrados/TF-2587-RF-4-B_S3_L001_R1.fastq.gz & /labgenomaarea2/valentina.pavelecini/EHI/filtrados/TF-2587-RF-4-B_S3_L001_R2.fastq.gz
2026/09/30 08:46:47 AM INFO: DIAMOND version: diamond version 2.2.6
2026/09/30 08:46:47 AM INFO: Filtering sequence files through DIAMOND blastx
2026/09/30 08:46:47 AM INFO: Filtering TF-2587-RF-4-B_S3_L001_R1.fastq.gz
2026/09/30 08:58:58 AM INFO: Found 35535 hits for TF-2587-RF-4-B_S3_L001_R1.fastq.gz
2026/09/30 08:58:58 AM INFO: Filtering TF-2587-RF-4-B_S3_L001_R2.fastq.gz
2026/09/30 09:11:32 AM INFO: Found 35744 hits for TF-2587-RF-4-B_S3_L001_R2.fastq.gz
2026/09/30 09:11:32 AM INFO: Finished DIAMOND prefilter phase
2026/09/30 09:11:32 AM INFO: Assigning sequences to SingleM packages with DIAMOND ..
2026/09/30 09:11:33 AM INFO: Extracting reads from 1 sample(s) across 59 package(s) using 2 thread(s)
Extracting reads: 100%|█████████████████████████████████████████████████████████| 59/59 [01:06<00:00,  1.13s/sample×pkg]
2026/09/30 09:12:40 AM INFO: After read extraction, 33278 sequence(s) remain
2026/09/30 09:12:40 AM INFO: Running taxonomic assignment ..
2026/09/30 09:12:40 AM INFO: Assigning taxonomy by singlem query ..
Querying taxonomy: 100%|█████████████████████████████████████████████████████████| 2891/2891 [01:30<00:00, 31.80 seqs/s]
2026/09/30 09:14:12 AM INFO: Finished running singlem query-based taxonomic assignment, now running diamond using 2 thread(s) ..
2026/09/30 09:14:12 AM INFO: Assigning taxonomy with DIAMOND blastx to 9289 OTUs (The 80.6% that were not assigned by smafa) ..
DIAMOND taxonomy: 100%|██████████████████████████████████████████████████████████| 118/118 [1:05:40<00:00, 33.39s/chunk]
2026/09/30 10:19:53 AM INFO: Finished running taxonomic assignment
2026/09/30 10:20:55 AM INFO: Finished
2026/09/30 10:20:56 AM INFO: Writing /labgenomaarea2/valentina.pavelecini/EHI/SingleM/RF-4-B_otu_table.tsv
2026/09/30 10:20:56 AM INFO: Writing taxonomic profile to /labgenomaarea2/valentina.pavelecini/EHI/SingleM/RF-4-B_taxonomic_profile.tsv
2026/09/30 10:20:56 AM INFO: Using minimum taxon coverage of 0.35
2026/09/30 10:20:56 AM INFO: Removing off-target OTUs from TF-2587-RF-4-B_S3_L001_R1
2026/09/30 10:20:56 AM INFO: Found 15457.02 assigned and 0.00 unassigned OTU coverage units
2026/09/30 10:20:56 AM INFO: After removing off-target OTUs, found 13080.66 assigned and 0.00 unassigned OTU coverage units
2026/09/30 10:20:56 AM INFO: Total OTU coverage by query: 2687.6175338801227
2026/09/30 10:20:56 AM INFO: Total OTU coverage by diamond: 10393.037546219548
2026/09/30 10:20:56 AM INFO: Applying species-wise expectation maximization algorithm to OTU table
2026/09/30 10:20:56 AM INFO: Found 0 species uniquely hitting >= 10 marker genes
2026/09/30 10:20:57 AM INFO: Species-wise EM converged in 56 steps
2026/09/30 10:20:57 AM INFO: Gathering equivalence classes
2026/09/30 10:20:57 AM INFO: Demultiplexing OTU table
2026/09/30 10:20:58 AM INFO: Finished expectation maximization
2026/09/30 10:20:58 AM INFO: Converting DIAMOND IDs to taxons
2026/09/30 10:21:19 AM INFO: Converted 1900 Diamond-assigned OTU taxon_ids to taxon strings
2026/09/30 10:21:19 AM INFO: Applying genus-wise expectation maximization algorithm to OTU table
2026/09/30 10:21:23 AM INFO: Genus-wise EM converged in 113 steps
2026/09/30 10:21:23 AM INFO: Gathering equivalence classes
2026/09/30 10:21:23 AM INFO: Demultiplexing OTU table
2026/09/30 10:21:23 AM INFO: Finished genus expectation maximization
2026/09/30 10:21:23 AM INFO: Total profile coverage after condense domain to species: 354.8656978489279
2026/09/30 10:21:23 AM INFO: Total profile coverage after push down: 354.865697848928
2026/09/30 10:21:23 AM INFO: Taxonomic level coverage:
2026/09/30 10:21:23 AM INFO: kingdom:   12.19%  2 taxons
2026/09/30 10:21:23 AM INFO: phylum:    8.27%   14 taxons
2026/09/30 10:21:23 AM INFO: class:     14.42%  18 taxons
2026/09/30 10:21:23 AM INFO: order:     10.41%  24 taxons
2026/09/30 10:21:23 AM INFO: family:    12.20%  27 taxons
2026/09/30 10:21:23 AM INFO: genus:     36.89%  30 taxons
2026/09/30 10:21:23 AM INFO: species:   5.61%   8 taxons
2026/09/30 10:21:23 AM INFO: Finished condense
```


### RF-5-B
```
singlem pipe \
    -1 /labgenomaarea2/valentina.pavelecini/EHI/filtrados/TF-2587-RF-5-B_S4_L001_R1.fastq.gz \
    -2 /labgenomaarea2/valentina.pavelecini/EHI/filtrados/TF-2587-RF-5-B_S4_L001_R2.fastq.gz \
    --otu-table /labgenomaarea2/valentina.pavelecini/EHI/SingleM/RF-5-B_otu_table.tsv \
    --taxonomic-profile /labgenomaarea2/valentina.pavelecini/EHI/SingleM/RF-5-B_taxonomic_profile.tsv \
    --threads 2
```

Output:
```
2026/09/28 02:42:10 PM INFO: SingleM v0.21.4
2026/09/28 02:42:10 PM INFO: Retrieval successful. Location of backpack is: /labgenomaarea2/valentina.pavelecini/EHI/SingleM/metapackage/S6.5.0.GTDB_r232.metapackage_20260319.smpkg.zb
2026/09/28 02:42:10 PM INFO: Loaded 59 SingleM packages
2026/09/28 02:42:15 PM INFO: Using as input 1 different pairs of sequence files e.g. /labgenomaarea2/valentina.pavelecini/EHI/filtrados/TF-2587-RF-5-B_S4_L001_R1.fastq.gz & /labgenoma>
2026/09/28 02:42:15 PM INFO: DIAMOND version: diamond version 2.2.6
2026/09/28 02:42:15 PM INFO: Filtering sequence files through DIAMOND blastx
2026/09/28 02:42:15 PM INFO: Filtering TF-2587-RF-5-B_S4_L001_R1.fastq.gz
^M                                                                                ^M2026/09/28 03:05:38 PM INFO: Found 81757 hits for TF-2587-RF-5-B_S4_L001_R1.fastq.gz
2026/09/28 03:05:38 PM INFO: Filtering TF-2587-RF-5-B_S4_L001_R2.fastq.gz
^M                                                                                ^M2026/09/28 03:29:00 PM INFO: Found 81504 hits for TF-2587-RF-5-B_S4_L001_R2.fastq.gz
2026/09/28 03:29:00 PM INFO: Finished DIAMOND prefilter phase
2026/09/28 03:29:00 PM INFO: Assigning sequences to SingleM packages with DIAMOND ..
2026/09/28 03:29:00 PM INFO: Extracting reads from 1 sample(s) across 59 package(s) using 2 thread(s)
2026/09/28 03:30:10 PM INFO: Finished extracting reads for chunk 1 of 59
2026/09/28 03:30:10 PM INFO: Finished extracting reads for chunk 2 of 59
2026/09/28 03:30:13 PM INFO: Finished extracting reads for chunk 3 of 59
2026/09/28 03:30:14 PM INFO: Finished extracting reads for chunk 4 of 59
2026/09/28 03:30:16 PM INFO: Finished extracting reads for chunk 5 of 59
2026/09/28 03:30:17 PM INFO: Finished extracting reads for chunk 6 of 59
2026/09/28 03:30:19 PM INFO: Finished extracting reads for chunk 7 of 59
2026/09/28 03:30:20 PM INFO: Finished extracting reads for chunk 8 of 59
2026/09/28 03:30:22 PM INFO: Finished extracting reads for chunk 9 of 59
2026/09/28 03:30:23 PM INFO: Finished extracting reads for chunk 10 of 59
2026/09/28 03:30:25 PM INFO: Finished extracting reads for chunk 11 of 59
2026/09/28 03:30:26 PM INFO: Finished extracting reads for chunk 12 of 59
2026/09/28 03:30:28 PM INFO: Finished extracting reads for chunk 13 of 59
2026/09/28 03:30:29 PM INFO: Finished extracting reads for chunk 14 of 59
2026/09/28 03:30:30 PM INFO: Finished extracting reads for chunk 15 of 59
2026/09/28 03:30:32 PM INFO: Finished extracting reads for chunk 16 of 59
2026/09/28 03:30:32 PM INFO: Finished extracting reads for chunk 17 of 59
2026/09/28 03:30:33 PM INFO: Finished extracting reads for chunk 18 of 59
2026/09/28 03:30:33 PM INFO: Finished extracting reads for chunk 19 of 59
2026/09/28 03:30:33 PM INFO: Finished extracting reads for chunk 20 of 59
2026/09/28 03:30:34 PM INFO: Finished extracting reads for chunk 21 of 59
2026/09/28 03:30:35 PM INFO: Finished extracting reads for chunk 22 of 59
2026/09/28 03:30:35 PM INFO: Finished extracting reads for chunk 23 of 59
2026/09/28 03:30:36 PM INFO: Finished extracting reads for chunk 24 of 59
2026/09/28 03:30:36 PM INFO: Finished extracting reads for chunk 25 of 59
2026/09/28 03:30:36 PM INFO: Finished extracting reads for chunk 26 of 59
2026/09/28 03:30:37 PM INFO: Finished extracting reads for chunk 27 of 59
2026/09/28 03:30:36 PM INFO: Finished extracting reads for chunk 26 of 59
2026/09/28 03:30:37 PM INFO: Finished extracting reads for chunk 27 of 59
2026/09/28 03:30:37 PM INFO: Finished extracting reads for chunk 28 of 59
2026/09/28 03:30:38 PM INFO: Finished extracting reads for chunk 29 of 59
2026/09/28 03:30:38 PM INFO: Finished extracting reads for chunk 30 of 59
2026/09/28 03:30:39 PM INFO: Finished extracting reads for chunk 31 of 59
2026/09/28 03:30:39 PM INFO: Finished extracting reads for chunk 32 of 59
2026/09/28 03:30:40 PM INFO: Finished extracting reads for chunk 33 of 59
2026/09/28 03:30:40 PM INFO: Finished extracting reads for chunk 34 of 59
2026/09/28 03:30:41 PM INFO: Finished extracting reads for chunk 35 of 59
2026/09/28 03:30:41 PM INFO: Finished extracting reads for chunk 36 of 59
2026/09/28 03:30:42 PM INFO: Finished extracting reads for chunk 37 of 59
2026/09/28 03:30:44 PM INFO: Finished extracting reads for chunk 38 of 59
2026/09/28 03:30:46 PM INFO: Finished extracting reads for chunk 39 of 59
2026/09/28 03:30:47 PM INFO: Finished extracting reads for chunk 40 of 59
2026/09/28 03:30:49 PM INFO: Finished extracting reads for chunk 41 of 59
2026/09/28 03:30:50 PM INFO: Finished extracting reads for chunk 42 of 59
2026/09/28 03:30:52 PM INFO: Finished extracting reads for chunk 43 of 59
2026/09/28 03:30:53 PM INFO: Finished extracting reads for chunk 44 of 59
2026/09/28 03:30:55 PM INFO: Finished extracting reads for chunk 45 of 59
2026/09/28 03:30:55 PM INFO: Finished extracting reads for chunk 46 of 59
2026/09/28 03:30:57 PM INFO: Finished extracting reads for chunk 47 of 59
2026/09/28 03:30:58 PM INFO: Finished extracting reads for chunk 48 of 59
2026/09/28 03:31:00 PM INFO: Finished extracting reads for chunk 49 of 59
2026/09/28 03:31:01 PM INFO: Finished extracting reads for chunk 50 of 59
2026/09/28 03:31:02 PM INFO: Finished extracting reads for chunk 51 of 59
2026/09/28 03:31:04 PM INFO: Finished extracting reads for chunk 52 of 59
2026/09/28 03:31:05 PM INFO: Finished extracting reads for chunk 53 of 59
2026/09/28 03:31:07 PM INFO: Finished extracting reads for chunk 54 of 59
2026/09/28 03:31:08 PM INFO: Finished extracting reads for chunk 55 of 59
2026/09/28 03:31:10 PM INFO: Finished extracting reads for chunk 56 of 59
2026/09/28 03:31:11 PM INFO: Finished extracting reads for chunk 57 of 59
2026/09/28 03:31:13 PM INFO: Finished extracting reads for chunk 58 of 59
2026/09/28 03:31:13 PM INFO: Finished extracting reads for chunk 59 of 59
2026/09/28 03:31:13 PM INFO: After read extraction, 73093 sequence(s) remain
2026/09/28 03:31:13 PM INFO: Running taxonomic assignment ..
2026/09/28 03:31:13 PM INFO: Assigning taxonomy by singlem query ..
2026/09/28 03:31:30 PM INFO: Progress: 189/7893 (2%)
2026/09/28 03:31:36 PM INFO: Progress: 1843/7893 (23%)
2026/09/28 03:31:43 PM INFO: Progress: 3538/7893 (44%)
2026/09/28 03:31:48 PM INFO: Progress: 5022/7893 (63%)
2026/09/28 03:31:53 PM INFO: Progress: 6579/7893 (83%)
2026/09/28 03:31:58 PM INFO: Finished running singlem query-based taxonomic assignment, now running diamond using 2 thread(s) ..
2026/09/28 03:31:58 PM INFO: Assigning taxonomy with DIAMOND blastx to 16790 OTUs (The 63.6% that were not assigned by smafa) ..
2026/09/28 03:34:44 PM INFO: Finished DIAMOND blastx chunk 1 of 118
2026/09/28 03:35:18 PM INFO: Finished DIAMOND blastx chunk 2 of 118
2026/09/28 03:36:11 PM INFO: Finished DIAMOND blastx chunk 3 of 118
2026/09/28 03:37:00 PM INFO: Finished DIAMOND blastx chunk 4 of 118
2026/09/28 03:39:05 PM INFO: Finished DIAMOND blastx chunk 5 of 118
2026/09/28 03:40:27 PM INFO: Finished DIAMOND blastx chunk 6 of 118
2026/09/28 03:41:46 PM INFO: Finished DIAMOND blastx chunk 7 of 118
2026/09/28 03:43:39 PM INFO: Finished DIAMOND blastx chunk 8 of 118
2026/09/28 03:44:29 PM INFO: Finished DIAMOND blastx chunk 9 of 118
2026/09/28 03:46:08 PM INFO: Finished DIAMOND blastx chunk 10 of 118
2026/09/28 03:47:48 PM INFO: Finished DIAMOND blastx chunk 11 of 118
2026/09/28 03:49:23 PM INFO: Finished DIAMOND blastx chunk 12 of 118
2026/09/28 03:50:24 PM INFO: Finished DIAMOND blastx chunk 13 of 118
2026/09/28 03:51:31 PM INFO: Finished DIAMOND blastx chunk 14 of 118
2026/09/28 03:53:40 PM INFO: Finished DIAMOND blastx chunk 15 of 118
2026/09/28 03:54:39 PM INFO: Finished DIAMOND blastx chunk 16 of 118
2026/09/28 03:55:20 PM INFO: Finished DIAMOND blastx chunk 17 of 118
2026/09/28 03:56:04 PM INFO: Finished DIAMOND blastx chunk 18 of 118
2026/09/28 03:58:02 PM INFO: Finished DIAMOND blastx chunk 19 of 118
2026/09/28 03:58:37 PM INFO: Finished DIAMOND blastx chunk 20 of 118
2026/09/28 04:00:42 PM INFO: Finished DIAMOND blastx chunk 21 of 118
2026/09/28 04:00:50 PM INFO: Finished DIAMOND blastx chunk 22 of 118
2026/09/28 04:02:37 PM INFO: Finished DIAMOND blastx chunk 23 of 118
2026/09/28 04:02:40 PM INFO: Finished DIAMOND blastx chunk 24 of 118
2026/09/28 04:04:21 PM INFO: Finished DIAMOND blastx chunk 25 of 118
2026/09/28 04:04:47 PM INFO: Finished DIAMOND blastx chunk 26 of 118
2026/09/28 04:06:00 PM INFO: Finished DIAMOND blastx chunk 27 of 118
2026/09/28 04:06:22 PM INFO: Finished DIAMOND blastx chunk 28 of 118
2026/09/28 04:07:51 PM INFO: Finished DIAMOND blastx chunk 29 of 118
2026/09/28 04:08:22 PM INFO: Finished DIAMOND blastx chunk 30 of 118
2026/09/28 04:10:57 PM INFO: Finished DIAMOND blastx chunk 31 of 118
2026/09/28 04:10:57 PM INFO: Finished DIAMOND blastx chunk 31 of 118
2026/09/28 04:10:57 PM INFO: Finished DIAMOND blastx chunk 32 of 118
2026/09/28 04:10:58 PM INFO: Finished DIAMOND blastx chunk 33 of 118
2026/09/28 04:10:59 PM INFO: Finished DIAMOND blastx chunk 34 of 118
2026/09/28 04:11:00 PM INFO: Finished DIAMOND blastx chunk 35 of 118
2026/09/28 04:11:00 PM INFO: Finished DIAMOND blastx chunk 36 of 118
2026/09/28 04:11:01 PM INFO: Finished DIAMOND blastx chunk 37 of 118
2026/09/28 04:11:02 PM INFO: Finished DIAMOND blastx chunk 38 of 118
2026/09/28 04:11:02 PM INFO: Finished DIAMOND blastx chunk 39 of 118
2026/09/28 04:11:02 PM INFO: Finished DIAMOND blastx chunk 40 of 118
2026/09/28 04:11:03 PM INFO: Finished DIAMOND blastx chunk 41 of 118
2026/09/28 04:11:04 PM INFO: Finished DIAMOND blastx chunk 42 of 118
2026/09/28 04:11:05 PM INFO: Finished DIAMOND blastx chunk 43 of 118
2026/09/28 04:11:05 PM INFO: Finished DIAMOND blastx chunk 44 of 118
2026/09/28 04:11:07 PM INFO: Finished DIAMOND blastx chunk 45 of 118
2026/09/28 04:11:07 PM INFO: Finished DIAMOND blastx chunk 46 of 118
2026/09/28 04:11:07 PM INFO: Finished DIAMOND blastx chunk 47 of 118
2026/09/28 04:11:07 PM INFO: Finished DIAMOND blastx chunk 48 of 118
2026/09/28 04:11:07 PM INFO: Finished DIAMOND blastx chunk 49 of 118
2026/09/28 04:11:08 PM INFO: Finished DIAMOND blastx chunk 50 of 118
2026/09/28 04:11:08 PM INFO: Finished DIAMOND blastx chunk 51 of 118
2026/09/28 04:11:08 PM INFO: Finished DIAMOND blastx chunk 52 of 118
2026/09/28 04:11:08 PM INFO: Finished DIAMOND blastx chunk 53 of 118
2026/09/28 04:11:08 PM INFO: Finished DIAMOND blastx chunk 54 of 118
2026/09/28 04:11:08 PM INFO: Finished DIAMOND blastx chunk 55 of 118
2026/09/28 04:11:09 PM INFO: Finished DIAMOND blastx chunk 56 of 118
2026/09/28 04:11:09 PM INFO: Finished DIAMOND blastx chunk 57 of 118
2026/09/28 04:11:09 PM INFO: Finished DIAMOND blastx chunk 58 of 118
2026/09/28 04:11:09 PM INFO: Finished DIAMOND blastx chunk 59 of 118
2026/09/28 04:11:09 PM INFO: Finished DIAMOND blastx chunk 60 of 118
2026/09/28 04:11:09 PM INFO: Finished DIAMOND blastx chunk 61 of 118
2026/09/28 04:11:10 PM INFO: Finished DIAMOND blastx chunk 62 of 118
2026/09/28 04:11:10 PM INFO: Finished DIAMOND blastx chunk 63 of 118
2026/09/28 04:11:10 PM INFO: Finished DIAMOND blastx chunk 64 of 118
2026/09/28 04:11:10 PM INFO: Finished DIAMOND blastx chunk 65 of 118
2026/09/28 04:11:10 PM INFO: Finished DIAMOND blastx chunk 66 of 118
2026/09/28 04:11:11 PM INFO: Finished DIAMOND blastx chunk 67 of 118
2026/09/28 04:11:11 PM INFO: Finished DIAMOND blastx chunk 68 of 118
2026/09/28 04:11:11 PM INFO: Finished DIAMOND blastx chunk 69 of 118
2026/09/28 04:11:11 PM INFO: Finished DIAMOND blastx chunk 70 of 118
2026/09/28 04:11:11 PM INFO: Finished DIAMOND blastx chunk 71 of 118
2026/09/28 04:11:12 PM INFO: Finished DIAMOND blastx chunk 72 of 118
2026/09/28 04:11:13 PM INFO: Finished DIAMOND blastx chunk 73 of 118
2026/09/28 04:11:14 PM INFO: Finished DIAMOND blastx chunk 74 of 118
2026/09/28 04:14:44 PM INFO: Finished DIAMOND blastx chunk 75 of 118
2026/09/28 04:14:50 PM INFO: Finished DIAMOND blastx chunk 76 of 118
2026/09/28 04:16:34 PM INFO: Finished DIAMOND blastx chunk 77 of 118
2026/09/28 04:16:47 PM INFO: Finished DIAMOND blastx chunk 78 of 118
2026/09/28 04:18:49 PM INFO: Finished DIAMOND blastx chunk 79 of 118
2026/09/28 04:18:51 PM INFO: Finished DIAMOND blastx chunk 80 of 118
2026/09/28 04:21:25 PM INFO: Finished DIAMOND blastx chunk 81 of 118
2026/09/28 04:21:35 PM INFO: Finished DIAMOND blastx chunk 82 of 118
2026/09/28 04:22:25 PM INFO: Finished DIAMOND blastx chunk 83 of 118
2026/09/28 04:22:28 PM INFO: Finished DIAMOND blastx chunk 84 of 118
2026/09/28 04:24:39 PM INFO: Finished DIAMOND blastx chunk 85 of 118
2026/09/28 04:25:28 PM INFO: Finished DIAMOND blastx chunk 86 of 118
2026/09/28 04:25:37 PM INFO: Finished DIAMOND blastx chunk 87 of 118
2026/09/28 04:26:29 PM INFO: Finished DIAMOND blastx chunk 88 of 118
2026/09/28 04:28:16 PM INFO: Finished DIAMOND blastx chunk 89 of 118
2026/09/28 04:28:35 PM INFO: Finished DIAMOND blastx chunk 90 of 118
2026/09/28 04:29:03 PM INFO: Finished DIAMOND blastx chunk 91 of 118
2026/09/28 04:29:25 PM INFO: Finished DIAMOND blastx chunk 92 of 118
2026/09/28 04:30:58 PM INFO: Finished DIAMOND blastx chunk 93 of 118
2026/09/28 04:31:07 PM INFO: Finished DIAMOND blastx chunk 94 of 118
2026/09/28 04:32:27 PM INFO: Finished DIAMOND blastx chunk 95 of 118
2026/09/28 04:32:48 PM INFO: Finished DIAMOND blastx chunk 96 of 118
2026/09/28 04:33:30 PM INFO: Finished DIAMOND blastx chunk 97 of 118
2026/09/28 04:33:51 PM INFO: Finished DIAMOND blastx chunk 98 of 118
2026/09/28 04:35:13 PM INFO: Finished DIAMOND blastx chunk 99 of 118
2026/09/28 04:35:39 PM INFO: Finished DIAMOND blastx chunk 100 of 118
2026/09/28 04:35:45 PM INFO: Finished DIAMOND blastx chunk 101 of 118
2026/09/28 04:36:12 PM INFO: Finished DIAMOND blastx chunk 102 of 118
2026/09/28 04:38:02 PM INFO: Finished DIAMOND blastx chunk 103 of 118
2026/09/28 04:38:41 PM INFO: Finished DIAMOND blastx chunk 104 of 118
2026/09/28 04:39:05 PM INFO: Finished DIAMOND blastx chunk 105 of 118
2026/09/28 04:39:40 PM INFO: Finished DIAMOND blastx chunk 106 of 118
2026/09/28 04:43:38 PM INFO: Finished DIAMOND blastx chunk 107 of 118
2026/09/28 04:44:26 PM INFO: Finished DIAMOND blastx chunk 108 of 118
2026/09/28 04:46:37 PM INFO: Finished DIAMOND blastx chunk 109 of 118
2026/09/28 04:47:10 PM INFO: Finished DIAMOND blastx chunk 110 of 118
2026/09/28 04:51:06 PM INFO: Finished DIAMOND blastx chunk 111 of 118
2026/09/28 04:52:18 PM INFO: Finished DIAMOND blastx chunk 112 of 118
2026/09/28 04:53:02 PM INFO: Finished DIAMOND blastx chunk 113 of 118
2026/09/28 04:53:30 PM INFO: Finished DIAMOND blastx chunk 114 of 118
2026/09/28 04:54:26 PM INFO: Finished DIAMOND blastx chunk 115 of 118
2026/09/28 04:55:07 PM INFO: Finished DIAMOND blastx chunk 116 of 118
2026/09/28 04:56:49 PM INFO: Finished DIAMOND blastx chunk 117 of 118
2026/09/28 04:57:28 PM INFO: Finished DIAMOND blastx chunk 118 of 118
2026/09/28 04:57:28 PM INFO: Finished running taxonomic assignment
2026/09/28 04:58:02 PM INFO: Finished
2026/09/28 04:58:02 PM INFO: Writing /labgenomaarea2/valentina.pavelecini/EHI/SingleM/RF-5-B_otu_table.tsv
2026/09/28 04:58:02 PM INFO: Writing taxonomic profile to /labgenomaarea2/valentina.pavelecini/EHI/SingleM/RF-5-B_taxonomic_profile.tsv
2026/09/28 04:58:02 PM INFO: Using minimum taxon coverage of 0.35
2026/09/28 04:58:02 PM INFO: Removing off-target OTUs from TF-2587-RF-5-B_S4_L001_R1
2026/09/28 04:58:02 PM INFO: Found 35791.95 assigned and 0.00 unassigned OTU coverage units
2026/09/28 04:58:02 PM INFO: After removing off-target OTUs, found 30091.35 assigned and 0.00 unassigned OTU coverage units
2026/09/28 04:58:02 PM INFO: Total OTU coverage by query: 11334.89855749553
2026/09/28 04:58:02 PM INFO: Total OTU coverage by diamond: 18756.45272374535
2026/09/28 04:58:02 PM INFO: Applying species-wise expectation maximization algorithm to OTU table
2026/09/28 04:58:02 PM INFO: Found 6 species uniquely hitting >= 10 marker genes
2026/09/28 04:58:06 PM INFO: Species-wise EM converged in 96 steps
2026/09/28 04:58:06 PM INFO: Gathering equivalence classes
2026/09/28 04:58:06 PM INFO: Demultiplexing OTU table
2026/09/28 04:58:06 PM INFO: Finished expectation maximization
2026/09/28 04:58:06 PM INFO: Converting DIAMOND IDs to taxons
2026/09/28 04:58:34 PM INFO: Converted 4603 Diamond-assigned OTU taxon_ids to taxon strings
2026/09/28 04:58:34 PM INFO: Applying genus-wise expectation maximization algorithm to OTU table
2026/09/28 04:58:38 PM INFO: Genus-wise EM converged in 79 steps
2026/09/28 04:58:38 PM INFO: Gathering equivalence classes
2026/09/28 04:58:38 PM INFO: Demultiplexing OTU table
2026/09/28 04:58:38 PM INFO: Finished genus expectation maximization
2026/09/28 04:58:39 PM INFO: Total profile coverage after condense domain to species: 844.656681119038
2026/09/28 04:58:39 PM INFO: Total profile coverage after push down: 844.6566811190384
2026/09/28 04:58:39 PM INFO: Taxonomic level coverage:
2026/09/28 04:58:39 PM INFO: kingdom:   3.68%   2 taxons
2026/09/28 04:58:39 PM INFO: phylum:    2.37%   20 taxons
2026/09/28 04:58:39 PM INFO: class:     5.40%   31 taxons
2026/09/28 04:58:39 PM INFO: order:     7.14%   47 taxons
2026/09/28 04:58:39 PM INFO: family:    11.16%  60 taxons
2026/09/28 04:58:39 PM INFO: genus:     46.45%  66 taxons
2026/09/28 04:58:39 PM INFO: species:   23.78%  27 taxons
2026/09/28 04:58:39 PM INFO: Finished condense
```

### RF-2-B
```
singlem pipe \
    -1 /labgenomaarea2/valentina.pavelecini/EHI/filtrados/TF-2587-RF-2-B_S2_L001_R1.fastq.gz \
    -2 /labgenomaarea2/valentina.pavelecini/EHI/filtrados/TF-2587-RF-2-B_S2_L001_R2.fastq.gz \
    --otu-table /labgenomaarea2/valentina.pavelecini/EHI/SingleM/RF-2-B_otu_table.tsv \
    --taxonomic-profile /labgenomaarea2/valentina.pavelecini/EHI/SingleM/RF-2-B_taxonomic_profile.tsv \
    --threads 2
```

Output:
```
2026/09/28 08:41:31 AM INFO: SingleM v0.21.4
2026/09/28 08:41:31 AM INFO: Retrieval successful. Location of backpack is: /labgenomaarea2/valentina.pavelecini/EHI/SingleM/metapackage/S6.5.0.GTDB_r232.metapackage_20260319.smpkg.zb
2026/09/28 08:41:31 AM INFO: Loaded 59 SingleM packages
2026/09/28 08:41:37 AM INFO: Using as input 1 different pairs of sequence files e.g. /labgenomaarea2/valentina.pavelecini/EHI/filtrados/TF-2587-RF-2-B_S2_L001_R1.fastq.gz & /labgenoma>
2026/09/28 08:41:37 AM INFO: DIAMOND version: diamond version 2.2.6
2026/09/28 08:41:37 AM INFO: Filtering sequence files through DIAMOND blastx
2026/09/28 08:41:37 AM INFO: Filtering TF-2587-RF-2-B_S2_L001_R1.fastq.gz
^M                                                                                ^M2026/09/28 09:19:59 AM INFO: Found 150227 hits for TF-2587-RF-2-B_S2_L001_R1.fastq.gz
2026/09/28 09:19:59 AM INFO: Filtering TF-2587-RF-2-B_S2_L001_R2.fastq.gz
^M                                                                                ^M2026/09/28 09:58:28 AM INFO: Found 150981 hits for TF-2587-RF-2-B_S2_L001_R2.fastq.gz
2026/09/28 09:58:28 AM INFO: Finished DIAMOND prefilter phase
2026/09/28 09:58:28 AM INFO: Assigning sequences to SingleM packages with DIAMOND ..
2026/09/28 09:58:28 AM INFO: Extracting reads from 1 sample(s) across 59 package(s) using 2 thread(s)
2026/09/28 10:00:33 AM INFO: Finished extracting reads for chunk 1 of 59
2026/09/28 10:00:34 AM INFO: Finished extracting reads for chunk 2 of 59
2026/09/28 10:00:38 AM INFO: Finished extracting reads for chunk 3 of 59
2026/09/28 10:00:40 AM INFO: Finished extracting reads for chunk 4 of 59
2026/09/28 10:00:44 AM INFO: Finished extracting reads for chunk 5 of 59
2026/09/28 10:00:45 AM INFO: Finished extracting reads for chunk 6 of 59
2026/09/28 10:00:49 AM INFO: Finished extracting reads for chunk 7 of 59
2026/09/28 10:00:51 AM INFO: Finished extracting reads for chunk 8 of 59
2026/09/28 10:00:54 AM INFO: Finished extracting reads for chunk 9 of 59
2026/09/28 10:00:57 AM INFO: Finished extracting reads for chunk 10 of 59
2026/09/28 10:01:00 AM INFO: Finished extracting reads for chunk 11 of 59
2026/09/28 10:01:03 AM INFO: Finished extracting reads for chunk 12 of 59
2026/09/28 10:01:05 AM INFO: Finished extracting reads for chunk 13 of 59
2026/09/28 10:01:08 AM INFO: Finished extracting reads for chunk 14 of 59
2026/09/28 10:01:10 AM INFO: Finished extracting reads for chunk 15 of 59
2026/09/28 10:01:12 AM INFO: Finished extracting reads for chunk 16 of 59
2026/09/28 10:01:12 AM INFO: Finished extracting reads for chunk 17 of 59
2026/09/28 10:01:15 AM INFO: Finished extracting reads for chunk 18 of 59
2026/09/28 10:01:15 AM INFO: Finished extracting reads for chunk 19 of 59
2026/09/28 10:01:16 AM INFO: Finished extracting reads for chunk 20 of 59
2026/09/28 10:01:17 AM INFO: Finished extracting reads for chunk 21 of 59
2026/09/28 10:01:18 AM INFO: Finished extracting reads for chunk 22 of 59
2026/09/28 10:01:19 AM INFO: Finished extracting reads for chunk 23 of 59
2026/09/28 10:01:20 AM INFO: Finished extracting reads for chunk 24 of 59
2026/09/28 10:01:21 AM INFO: Finished extracting reads for chunk 25 of 59
2026/09/28 10:01:21 AM INFO: Finished extracting reads for chunk 26 of 59
2026/09/28 10:01:22 AM INFO: Finished extracting reads for chunk 27 of 59
2026/09/28 10:01:23 AM INFO: Finished extracting reads for chunk 28 of 59
2026/09/28 10:01:24 AM INFO: Finished extracting reads for chunk 29 of 59
2026/09/28 10:01:25 AM INFO: Finished extracting reads for chunk 30 of 59
2026/09/28 10:01:26 AM INFO: Finished extracting reads for chunk 31 of 59
2026/09/28 10:01:27 AM INFO: Finished extracting reads for chunk 32 of 59
2026/09/28 10:01:28 AM INFO: Finished extracting reads for chunk 33 of 59
2026/09/28 10:01:28 AM INFO: Finished extracting reads for chunk 34 of 59
2026/09/28 10:01:30 AM INFO: Finished extracting reads for chunk 35 of 59
2026/09/28 10:01:30 AM INFO: Finished extracting reads for chunk 36 of 59
2026/09/28 10:01:33 AM INFO: Finished extracting reads for chunk 37 of 59
2026/09/28 10:01:37 AM INFO: Finished extracting reads for chunk 38 of 59
2026/09/28 10:01:40 AM INFO: Finished extracting reads for chunk 39 of 59
2026/09/28 10:01:41 AM INFO: Finished extracting reads for chunk 40 of 59
2026/09/28 10:01:46 AM INFO: Finished extracting reads for chunk 41 of 59
2026/09/28 10:01:46 AM INFO: Finished extracting reads for chunk 42 of 59
2026/09/28 10:01:50 AM INFO: Finished extracting reads for chunk 43 of 59
2026/09/28 10:01:51 AM INFO: Finished extracting reads for chunk 44 of 59
2026/09/28 10:01:56 AM INFO: Finished extracting reads for chunk 45 of 59
2026/09/28 10:01:56 AM INFO: Finished extracting reads for chunk 46 of 59
2026/09/28 10:02:00 AM INFO: Finished extracting reads for chunk 47 of 59
2026/09/28 10:02:02 AM INFO: Finished extracting reads for chunk 48 of 59
2026/09/28 10:02:05 AM INFO: Finished extracting reads for chunk 49 of 59
2026/09/28 10:02:07 AM INFO: Finished extracting reads for chunk 50 of 59
2026/09/28 10:02:09 AM INFO: Finished extracting reads for chunk 51 of 59
2026/09/28 10:02:12 AM INFO: Finished extracting reads for chunk 52 of 59
2026/09/28 10:02:14 AM INFO: Finished extracting reads for chunk 53 of 59
2026/09/28 10:02:17 AM INFO: Finished extracting reads for chunk 54 of 59
2026/09/28 10:02:20 AM INFO: Finished extracting reads for chunk 55 of 59
2026/09/28 10:02:23 AM INFO: Finished extracting reads for chunk 56 of 59
2026/09/28 10:02:24 AM INFO: Finished extracting reads for chunk 57 of 59
2026/09/28 10:02:28 AM INFO: Finished extracting reads for chunk 58 of 59
2026/09/28 10:02:28 AM INFO: Finished extracting reads for chunk 59 of 59
2026/09/28 10:02:28 AM INFO: After read extraction, 139297 sequence(s) remain
2026/09/28 10:02:28 AM INFO: Running taxonomic assignment ..
2026/09/28 10:02:28 AM INFO: Assigning taxonomy by singlem query ..
2026/09/28 10:02:55 AM INFO: Progress: 330/12696 (2%)
2026/09/28 10:03:04 AM INFO: Progress: 640/12696 (5%)
2026/09/28 10:03:13 AM INFO: Progress: 923/12696 (7%)
2026/09/28 10:03:22 AM INFO: Progress: 1267/12696 (9%)
2026/09/28 10:03:31 AM INFO: Progress: 1581/12696 (12%)
2026/09/28 10:03:40 AM INFO: Progress: 1885/12696 (14%)
2026/09/28 10:03:50 AM INFO: Progress: 2192/12696 (17%)
2026/09/28 10:03:59 AM INFO: Progress: 2536/12696 (19%)
2026/09/28 10:04:08 AM INFO: Progress: 2815/12696 (22%)
2026/09/28 10:04:17 AM INFO: Progress: 3133/12696 (24%)
2026/09/28 10:04:26 AM INFO: Progress: 3463/12696 (27%)
2026/09/28 10:04:35 AM INFO: Progress: 3709/12696 (29%)
2026/09/28 10:04:44 AM INFO: Progress: 4015/12696 (31%)
2026/09/28 10:04:53 AM INFO: Progress: 4331/12696 (34%)
2026/09/28 10:05:03 AM INFO: Progress: 4571/12696 (36%)
2026/09/28 10:05:13 AM INFO: Progress: 4867/12696 (38%)
2026/09/28 10:05:25 AM INFO: Progress: 5451/12696 (42%)
2026/09/28 10:05:41 AM INFO: Progress: 5577/12696 (43%)
2026/09/28 10:05:51 AM INFO: Progress: 5656/12696 (44%)
2026/09/28 10:05:58 AM INFO: Progress: 5723/12696 (45%)
2026/09/28 10:06:05 AM INFO: Progress: 5804/12696 (45%)
2026/09/28 10:06:13 AM INFO: Progress: 5838/12696 (45%)
2026/09/28 10:06:19 AM INFO: Progress: 5900/12696 (46%)
2026/09/28 10:06:28 AM INFO: Progress: 6247/12696 (49%)
2026/09/28 10:06:37 AM INFO: Progress: 6558/12696 (51%)
2026/09/28 10:06:46 AM INFO: Progress: 6881/12696 (54%)
2026/09/28 10:06:56 AM INFO: Progress: 7204/12696 (56%)
2026/09/28 10:07:05 AM INFO: Progress: 7536/12696 (59%)
2026/09/28 10:07:14 AM INFO: Progress: 7820/12696 (61%)
2026/09/28 10:07:23 AM INFO: Progress: 8018/12696 (63%)
2026/09/28 10:07:33 AM INFO: Progress: 8330/12696 (65%)
2026/09/28 10:07:42 AM INFO: Progress: 8649/12696 (68%)
2026/09/28 10:07:51 AM INFO: Progress: 8890/12696 (70%)
2026/09/28 10:08:01 AM INFO: Progress: 9153/12696 (72%)
2026/09/28 10:08:10 AM INFO: Progress: 9466/12696 (74%)
2026/09/28 10:08:19 AM INFO: Progress: 9749/12696 (76%)
2026/09/28 10:08:28 AM INFO: Progress: 10044/12696 (79%)
2026/09/28 10:08:38 AM INFO: Progress: 10303/12696 (81%)
2026/09/28 10:08:47 AM INFO: Progress: 10598/12696 (83%)
2026/09/28 10:08:57 AM INFO: Progress: 10917/12696 (85%)
2026/09/28 10:09:06 AM INFO: Progress: 11251/12696 (88%)
2026/09/28 10:09:15 AM INFO: Progress: 11579/12696 (91%)
2026/09/28 10:09:24 AM INFO: Progress: 11846/12696 (93%)
2026/09/28 10:09:33 AM INFO: Progress: 12096/12696 (95%)
2026/09/28 10:09:42 AM INFO: Progress: 12387/12696 (97%)
2026/09/28 10:09:52 AM INFO: Progress: 12696/12696 (100%)
2026/09/28 10:09:52 AM INFO: Finished running singlem query-based taxonomic assignment, now running diamond using 2 thread(s) ..
2026/09/28 10:09:52 AM INFO: Assigning taxonomy with DIAMOND blastx to 42014 OTUs (The 81.6% that were not assigned by smafa) ..
2026/09/28 10:16:56 AM INFO: Finished DIAMOND blastx chunk 1 of 118
2026/09/28 10:17:06 AM INFO: Finished DIAMOND blastx chunk 2 of 118
2026/09/28 10:20:12 AM INFO: Finished DIAMOND blastx chunk 3 of 118
2026/09/28 10:20:18 AM INFO: Finished DIAMOND blastx chunk 4 of 118
2026/09/28 10:27:23 AM INFO: Finished DIAMOND blastx chunk 5 of 118
2026/09/28 10:27:37 AM INFO: Finished DIAMOND blastx chunk 6 of 118
2026/09/28 10:34:05 AM INFO: Finished DIAMOND blastx chunk 7 of 118
2026/09/28 10:34:35 AM INFO: Finished DIAMOND blastx chunk 8 of 118
2026/09/28 10:39:15 AM INFO: Finished DIAMOND blastx chunk 9 of 118
2026/09/28 10:40:43 AM INFO: Finished DIAMOND blastx chunk 10 of 118
2026/09/28 10:45:57 AM INFO: Finished DIAMOND blastx chunk 11 of 118
2026/09/28 10:47:45 AM INFO: Finished DIAMOND blastx chunk 12 of 118
2026/09/28 10:52:14 AM INFO: Finished DIAMOND blastx chunk 13 of 118
2026/09/28 10:53:59 AM INFO: Finished DIAMOND blastx chunk 14 of 118
2026/09/28 11:03:09 AM INFO: Finished DIAMOND blastx chunk 15 of 118
2026/09/28 11:07:23 AM INFO: Finished DIAMOND blastx chunk 16 of 118
2026/09/28 11:07:56 AM INFO: Finished DIAMOND blastx chunk 17 of 118
2026/09/28 11:13:07 AM INFO: Finished DIAMOND blastx chunk 18 of 118
2026/09/28 11:15:38 AM INFO: Finished DIAMOND blastx chunk 19 of 118
2026/09/28 11:19:14 AM INFO: Finished DIAMOND blastx chunk 20 of 118
2026/09/28 11:21:26 AM INFO: Finished DIAMOND blastx chunk 21 of 118
2026/09/28 11:24:25 AM INFO: Finished DIAMOND blastx chunk 22 of 118
2026/09/28 11:24:33 AM INFO: Finished DIAMOND blastx chunk 23 of 118
2026/09/28 11:28:44 AM INFO: Finished DIAMOND blastx chunk 24 of 118
2026/09/28 11:28:55 AM INFO: Finished DIAMOND blastx chunk 25 of 118
2026/09/28 11:32:27 AM INFO: Finished DIAMOND blastx chunk 26 of 118
2026/09/28 11:33:39 AM INFO: Finished DIAMOND blastx chunk 27 of 118
2026/09/28 11:35:55 AM INFO: Finished DIAMOND blastx chunk 28 of 118
2026/09/28 11:39:56 AM INFO: Finished DIAMOND blastx chunk 29 of 118
2026/09/28 11:40:49 AM INFO: Finished DIAMOND blastx chunk 30 of 118
2026/09/28 11:45:30 AM INFO: Finished DIAMOND blastx chunk 31 of 118
2026/09/28 11:45:31 AM INFO: Finished DIAMOND blastx chunk 32 of 118
2026/09/28 11:45:31 AM INFO: Finished DIAMOND blastx chunk 33 of 118
2026/09/28 11:45:31 AM INFO: Finished DIAMOND blastx chunk 34 of 118
2026/09/28 11:45:32 AM INFO: Finished DIAMOND blastx chunk 35 of 118
2026/09/28 11:45:32 AM INFO: Finished DIAMOND blastx chunk 36 of 118
2026/09/28 11:45:33 AM INFO: Finished DIAMOND blastx chunk 37 of 118
2026/09/28 11:45:33 AM INFO: Finished DIAMOND blastx chunk 38 of 118
2026/09/28 11:45:34 AM INFO: Finished DIAMOND blastx chunk 39 of 118
2026/09/28 11:45:34 AM INFO: Finished DIAMOND blastx chunk 40 of 118
2026/09/28 11:45:34 AM INFO: Finished DIAMOND blastx chunk 41 of 118
2026/09/28 11:45:34 AM INFO: Finished DIAMOND blastx chunk 42 of 118
2026/09/28 11:45:36 AM INFO: Finished DIAMOND blastx chunk 43 of 118
2026/09/28 11:45:36 AM INFO: Finished DIAMOND blastx chunk 44 of 118
2026/09/28 11:45:37 AM INFO: Finished DIAMOND blastx chunk 45 of 118
2026/09/28 11:45:37 AM INFO: Finished DIAMOND blastx chunk 46 of 118
2026/09/28 11:45:38 AM INFO: Finished DIAMOND blastx chunk 47 of 118
2026/09/28 11:45:38 AM INFO: Finished DIAMOND blastx chunk 48 of 118
2026/09/28 11:45:39 AM INFO: Finished DIAMOND blastx chunk 49 of 118
2026/09/28 11:45:39 AM INFO: Finished DIAMOND blastx chunk 50 of 118
2026/09/28 11:45:39 AM INFO: Finished DIAMOND blastx chunk 51 of 118
2026/09/28 11:45:39 AM INFO: Finished DIAMOND blastx chunk 52 of 118
2026/09/28 11:45:40 AM INFO: Finished DIAMOND blastx chunk 53 of 118
2026/09/28 11:45:40 AM INFO: Finished DIAMOND blastx chunk 54 of 118
2026/09/28 11:45:40 AM INFO: Finished DIAMOND blastx chunk 55 of 118
2026/09/28 11:45:40 AM INFO: Finished DIAMOND blastx chunk 56 of 118
2026/09/28 11:45:40 AM INFO: Finished DIAMOND blastx chunk 57 of 118
2026/09/28 11:45:40 AM INFO: Finished DIAMOND blastx chunk 58 of 118
2026/09/28 11:45:41 AM INFO: Finished DIAMOND blastx chunk 59 of 118
2026/09/28 11:45:41 AM INFO: Finished DIAMOND blastx chunk 60 of 118
2026/09/28 11:45:41 AM INFO: Finished DIAMOND blastx chunk 61 of 118
2026/09/28 11:45:41 AM INFO: Finished DIAMOND blastx chunk 62 of 118
2026/09/28 11:45:41 AM INFO: Finished DIAMOND blastx chunk 63 of 118
2026/09/28 11:45:41 AM INFO: Finished DIAMOND blastx chunk 64 of 118
2026/09/28 11:45:42 AM INFO: Finished DIAMOND blastx chunk 65 of 118
2026/09/28 11:45:42 AM INFO: Finished DIAMOND blastx chunk 66 of 118
2026/09/28 11:45:43 AM INFO: Finished DIAMOND blastx chunk 67 of 118
2026/09/28 11:45:43 AM INFO: Finished DIAMOND blastx chunk 68 of 118
2026/09/28 11:45:43 AM INFO: Finished DIAMOND blastx chunk 69 of 118
2026/09/28 11:45:43 AM INFO: Finished DIAMOND blastx chunk 70 of 118
2026/09/28 11:45:44 AM INFO: Finished DIAMOND blastx chunk 71 of 118
2026/09/28 11:45:44 AM INFO: Finished DIAMOND blastx chunk 72 of 118
2026/09/28 11:45:48 AM INFO: Finished DIAMOND blastx chunk 73 of 118
2026/09/28 11:45:48 AM INFO: Finished DIAMOND blastx chunk 74 of 118
2026/09/28 11:54:05 AM INFO: Finished DIAMOND blastx chunk 75 of 118
2026/09/28 11:55:24 AM INFO: Finished DIAMOND blastx chunk 76 of 118
2026/09/28 12:00:05 PM INFO: Finished DIAMOND blastx chunk 77 of 118
2026/09/28 12:00:36 PM INFO: Finished DIAMOND blastx chunk 78 of 118
2026/09/28 12:06:36 PM INFO: Finished DIAMOND blastx chunk 79 of 118
2026/09/28 12:07:04 PM INFO: Finished DIAMOND blastx chunk 80 of 118
2026/09/28 12:12:45 PM INFO: Finished DIAMOND blastx chunk 81 of 118
2026/09/28 12:13:47 PM INFO: Finished DIAMOND blastx chunk 82 of 118
2026/09/28 12:16:41 PM INFO: Finished DIAMOND blastx chunk 83 of 118
2026/09/28 12:17:12 PM INFO: Finished DIAMOND blastx chunk 84 of 118
2026/09/28 12:20:28 PM INFO: Finished DIAMOND blastx chunk 85 of 118
2026/09/28 12:21:10 PM INFO: Finished DIAMOND blastx chunk 86 of 118
2026/09/28 12:23:34 PM INFO: Finished DIAMOND blastx chunk 87 of 118
2026/09/28 12:24:01 PM INFO: Finished DIAMOND blastx chunk 88 of 118
2026/09/28 12:29:48 PM INFO: Finished DIAMOND blastx chunk 89 of 118
2026/09/28 12:30:23 PM INFO: Finished DIAMOND blastx chunk 90 of 118
2026/09/28 12:31:38 PM INFO: Finished DIAMOND blastx chunk 91 of 118
2026/09/28 12:32:03 PM INFO: Finished DIAMOND blastx chunk 92 of 118
2026/09/28 12:34:50 PM INFO: Finished DIAMOND blastx chunk 93 of 118
2026/09/28 12:35:34 PM INFO: Finished DIAMOND blastx chunk 94 of 118
2026/09/28 12:39:30 PM INFO: Finished DIAMOND blastx chunk 95 of 118
2026/09/28 12:40:24 PM INFO: Finished DIAMOND blastx chunk 96 of 118
2026/09/28 12:42:26 PM INFO: Finished DIAMOND blastx chunk 97 of 118
2026/09/28 12:43:01 PM INFO: Finished DIAMOND blastx chunk 98 of 118
2026/09/28 12:46:15 PM INFO: Finished DIAMOND blastx chunk 99 of 118
2026/09/28 12:47:20 PM INFO: Finished DIAMOND blastx chunk 100 of 118
2026/09/28 12:47:31 PM INFO: Finished DIAMOND blastx chunk 101 of 118
2026/09/28 12:48:40 PM INFO: Finished DIAMOND blastx chunk 102 of 118
2026/09/28 12:51:58 PM INFO: Finished DIAMOND blastx chunk 103 of 118
2026/09/28 12:52:52 PM INFO: Finished DIAMOND blastx chunk 104 of 118
2026/09/28 12:54:30 PM INFO: Finished DIAMOND blastx chunk 105 of 118
2026/09/28 12:55:04 PM INFO: Finished DIAMOND blastx chunk 106 of 118
2026/09/28 01:03:15 PM INFO: Finished DIAMOND blastx chunk 107 of 118
2026/09/28 01:04:17 PM INFO: Finished DIAMOND blastx chunk 108 of 118
2026/09/28 01:09:50 PM INFO: Finished DIAMOND blastx chunk 109 of 118
2026/09/28 01:10:04 PM INFO: Finished DIAMOND blastx chunk 110 of 118
2026/09/28 01:20:12 PM INFO: Finished DIAMOND blastx chunk 111 of 118
2026/09/28 01:20:56 PM INFO: Finished DIAMOND blastx chunk 112 of 118
2026/09/28 01:22:34 PM INFO: Finished DIAMOND blastx chunk 113 of 118
2026/09/28 01:23:14 PM INFO: Finished DIAMOND blastx chunk 114 of 118
2026/09/28 01:25:45 PM INFO: Finished DIAMOND blastx chunk 115 of 118
2026/09/28 01:25:49 PM INFO: Finished DIAMOND blastx chunk 116 of 118
2026/09/28 01:32:35 PM INFO: Finished DIAMOND blastx chunk 117 of 118
2026/09/28 01:33:23 PM INFO: Finished DIAMOND blastx chunk 118 of 118
2026/09/28 01:33:23 PM INFO: Finished running taxonomic assignment
2026/09/28 01:34:20 PM INFO: Finished
2026/09/28 01:34:20 PM INFO: Writing /labgenomaarea2/valentina.pavelecini/EHI/SingleM/RF-2-B_otu_table.tsv
2026/09/28 01:34:20 PM INFO: Writing taxonomic profile to /labgenomaarea2/valentina.pavelecini/EHI/SingleM/RF-2-B_taxonomic_profile.tsv
2026/09/28 01:34:20 PM INFO: Using minimum taxon coverage of 0.35
2026/09/28 01:34:20 PM INFO: Removing off-target OTUs from TF-2587-RF-2-B_S2_L001_R1
2026/09/28 01:34:20 PM INFO: Found 69521.07 assigned and 0.00 unassigned OTU coverage units
2026/09/28 01:34:20 PM INFO: After removing off-target OTUs, found 59802.04 assigned and 0.00 unassigned OTU coverage units
2026/09/28 01:34:20 PM INFO: Total OTU coverage by query: 11717.857394122675
2026/09/28 01:34:20 PM INFO: Total OTU coverage by diamond: 48084.18592057608
2026/09/28 01:34:20 PM INFO: Applying species-wise expectation maximization algorithm to OTU table
2026/09/28 01:34:20 PM INFO: Found 4 species uniquely hitting >= 10 marker genes
2026/09/28 01:34:23 PM INFO: Species-wise EM converged in 57 steps
2026/09/28 01:34:23 PM INFO: Gathering equivalence classes
2026/09/28 01:34:23 PM INFO: Demultiplexing OTU table
2026/09/28 01:34:23 PM INFO: Finished expectation maximization
2026/09/28 01:34:23 PM INFO: Converting DIAMOND IDs to taxons
2026/09/28 01:35:10 PM INFO: Converted 9156 Diamond-assigned OTU taxon_ids to taxon strings
2026/09/28 01:35:10 PM INFO: Applying genus-wise expectation maximization algorithm to OTU table
2026/09/28 01:35:24 PM INFO: Genus-wise EM converged in 217 steps
2026/09/28 01:35:24 PM INFO: Gathering equivalence classes
2026/09/28 01:35:24 PM INFO: Demultiplexing OTU table
2026/09/28 01:35:24 PM INFO: Finished genus expectation maximization
2026/09/28 01:35:24 PM INFO: Total profile coverage after condense domain to species: 1663.716928486934
2026/09/28 01:35:24 PM INFO: Total profile coverage after push down: 1663.7169284869337
2026/09/28 01:35:24 PM INFO: Taxonomic level coverage:
2026/09/28 01:35:24 PM INFO: kingdom:   2.33%   2 taxons
2026/09/28 01:35:24 PM INFO: phylum:    2.86%   22 taxons
2026/09/28 01:35:24 PM INFO: class:     7.56%   46 taxons
2026/09/28 01:35:24 PM INFO: order:     8.74%   79 taxons
2026/09/28 01:35:24 PM INFO: family:    15.66%  133 taxons
2026/09/28 01:35:24 PM INFO: genus:     54.84%  126 taxons
2026/09/28 01:35:24 PM INFO: species:   8.01%   15 taxons
2026/09/28 01:35:24 PM INFO: Finished condense
```

Agora, terminamos o pré-processamento dos dados e iremos prosseguir para a terceira parte: Assembly and Binning.

# Agrupamento e categorização: Agrupamento metagenômico

```
megahit \
    -t {threads} \
    --verbose \
    --min-contig-len 1500 \
    -1 {input.r1} -2 {input.r2} \
    -f \
    -o {config[workdir]}/{wildcards.PRB}_{wildcards.EHI}_assembly
```

Neste passo, iremos reconstruir o genoma dos microorganismos presentes nas amostras. O material genético de todos os organismos presentes nessa amostra serão alvo do sequenciamento, para que a comunidade microbiana seja estudada por completo simultâneamente.

Estaremos usando o Megahit, devido a ser o agrupador padrão da pipeline do EHI, sua simplicidade e aos requisitos de memória altos demais do Metaspades. Instalamos ele com ```conda install -c bioconda megahit```

Temos duas opções: rodar todas as amostras no Megahit, uma de cada vez individualmente (individual assembly), ou agrupá-las e então rodar no Megahit (coassembly). Como não fizemos a etapa de remover genoma hospedeiro, que é necessário para o coassembly, iremos em compensação fazer com o reads filtrados diretamente. Se não der certo, vamos fazer individual assembly.

Primeiro, abrimos uma janela do tmux com ```tmux new -s megahit``` e definimos os parâmetros da sessão para ```srun -N 1 -n 1 -c 24 -t 24:00:00 --pty bash -i```, em que:
- ```-N 1``` = 1 máquina
- ```-n 1``` = 1 tarefa
- ```-c 24``` 24 CPUs/cores para essa tarefa
- ```-t 24:00:00``` = 24 horas
```--pty bash -i``` = abre um shell interativo

Depois, definimos as variáveis R1 e R2 como, respectivamente, todos os reads filtrados R1 e todos os reads filtrados R2:
```
R1="/labgenomaarea2/valentina.pavelecini/EHI/filtrados/TF-2587-RF-1-B_S1_L001_R1.fastq.gz,/labgenomaarea2/valentina.pavelecini/EHI/filtrados/TF-2587-RF-2-B_S2_L001_R1.fastq.gz,/labgenomaarea2/valentina.pavelecini/EHI/filtrados/TF-2587-RF-4-B_S3_L001_R1.fastq.gz,/labgenomaarea2/valentina.pavelecini/EHI/filtrados/TF-2587-RF-5-B_S4_L001_R1.fastq.gz,/labgenomaarea2/valentina.pavelecini/EHI/filtrados/TF-2587-PM-1-A_R1.fastq.gz,/labgenomaarea2/valentina.pavelecini/EHI/filtrados/TF-2587-PM-5-A_S7_L001_R1.fastq.gz"

R2="/labgenomaarea2/valentina.pavelecini/EHI/filtrados/TF-2587-RF-1-B_S1_L001_R2.fastq.gz,/labgenomaarea2/valentina.pavelecini/EHI/filtrados/TF-2587-RF-2-B_S2_L001_R2.fastq.gz,/labgenomaarea2/valentina.pavelecini/EHI/filtrados/TF-2587-RF-4-B_S3_L001_R2.fastq.gz,/labgenomaarea2/valentina.pavelecini/EHI/filtrados/TF-2587-RF-5-B_S4_L001_R2.fastq.gz,/labgenomaarea2/valentina.pavelecini/EHI/filtrados/TF-2587-PM-1-A_R2.fastq.gz,/labgenomaarea2/valentina.pavelecini/EHI/filtrados/TF-2587-PM-5-A_S7_L001_R2.fastq.gz"
```

Depois, criamos uma parta dentro de Megahit chamada ```coassembly```, em que será salvo o output do comando, que vai ser mais ou menos assim:

```
megahit \
    -t 24 \
    --verbose \
    --min-contig-len 1500 \
    -1 "$R1" \
    -2 "$R2" \
    -f \
    -o /labgenomaarea2/valentina.pavelecini/EHI/Megahit/coassembly \
    &> /labgenomaarea2/valentina.pavelecini/EHI/Megahit/coassembly/megahit.log
```
Em que:
- ```-t 24``` = usa os 24 CPUs que reservamos.
- ```-1 "$R1"``` = usa as seis amostras R1 que colocamos na variável.
- ```-2 "$R2"``` = usa as seis amostras R2 que colocamos na variável.
- ```--min-contig-len 1500``` = mantém contigs (sequências de DNA reconstruídas a partir de vários fragmentos menores/reads) maior que 1500 bp.
- ```-f``` = força a execução caso o diretório de saída já exista.
- ```-o /labgenomaarea2/valentina.pavelecini/EHI/Megahit/coassembly \``` = coloca os resultados aqui.
- ```&> /labgenomaarea2/valentina.pavelecini/EHI/Megahit/coassembly/megahit.log``` = salva output no arquivo .log.

Output:
Arquivo foi copiado para o computador com o comando abaixo e está disponível neste repositório em ```megahit.log```
```
scp -J valentina.pavelecini@marfim.lad.pucrs.br `
valentina.pavelecini@pantanal.lad.pucrs.br:/labgenomaarea2/valentina.pavelecini/EHI/Megahit/coassembly/megahit.log `
C:\Users\labgenoma\Downloads\
```


Arquivos criados:
- ```final.contigs.fa``` = resultado final do coassembly.
- ```done``` = marcador criado pelo MEGAHIT indicando que a execução terminou.
- ```megahit.log``` = log da execução para verificar se houve erros.
- ```log``` = informações da execução.
- ```options.json``` = parâmetros usados pelo MEGAHIT.
- ```checkpoints.txt``` = informações sobre o progresso/checkpoints.
- ```intermediate_contigs``` = pasta com resultados intermediários produzidos durante as diferentes etapas de assembly.



## 05/10/2026

Vamos fazer também a etapa do QUAST, para obtermos algumas estatísticas gerais do assembly:
```
quast \
    -o {output.report} \
    --threads {threads} \
    {input.assembly}

```

Vamos fazer isso na janela do tmux que criamos antes, entrando nela com ```tmux at```. Vamos pedir ```srun -N 1 -n 1 -c 24 -t 6:00:00 --pty bash -i``` (1 máquina, 1 tarefa, 24 CPUs/cores para essa tarefa, por 6 horas). Menos tempo dessa vez porque é um comando mais leve. Vamos criar também um diretório específico para o QUAST com ```mkdir QUAST```. Então, vamos baixar o software com ```conda install -c bioconda quast```.

E no nosso caso, para rodar o comando, utilizamos o ```final.contigs.fa```. E claro, os outputs serão salvos em ```quast.log```.

```
quast \
    -o /labgenomaarea2/valentina.pavelecini/EHI/Megahit/QUAST \
    --threads 24 \
    /labgenomaarea2/valentina.pavelecini/EHI/Megahit/coassembly/final.contigs.fa \
    &> /labgenomaarea2/valentina.pavelecini/EHI/Megahit/QUAST/quast.log
```

## 07/10/2026

Interpretando os dados de report.tsv:

Número total de contigs    63.170                             A montagem é bastante fragmentada
Comprimento total          256.725.534 bp (~256,7 Mb)         Quantidade total de sequência montada
Maior contig	           542.717 bp	                      O maior fragmento montado tem ~543 kb
N50                        5.267 bp                           Metade da montagem está em contigs ≥ 5,3 kb
N90                        1.736 bp                           90% da montagem está em contigs ≥ 1,7 kb
Contigs ≥ 5 kb             8.203                              8.203 contigs têm pelo menos 5 kb
Contigs ≥ 10 kb            3.333	                          3.333 contigs têm pelo menos 10 kb
Contigs ≥ 25 kb            1.044                              1.044 contigs têm pelo menos 25 kb
Contigs ≥ 50 kb            423	                              423 contigs têm pelo menos ≥50 kb
GC                         47,24%	                          Conteúdo Guanina/Citosina médio da montagem é 47,24%
N's/100 kbp                0                                  Não há bases ambíguas N na montagem


# Mapeamento do agrupamento:

Assim, a próxima etapa é mapear gerar informações de cobertura dos contigs do agrupamento (coassembly), que serão usadas pelos programas de binning para agrupar contigs em possíveis MAGs.

_______________________________________________________________________________________

Na primeira etapa, organizaremos os contigs do agrupamento em um índice com o bowtie2:

```
bowtie2-build \
    --large-index \
    --threads {threads} \
    {input.contigs} {output.contigs}
```

Para isso, primeiro vamos abrir a janela do tmux com ```tmux new -s bowtie2```, e iniciar os parâmetros da sessão com ```srun -N 1 -n 1 -c 24 -t 6:00:00 --pty bash -i```, os mesmos de antes. Também precisamos baixar o bowtie2 e criar um diretório para estes resultados, fazemos isso com ```conda install -c bioconda bowtie2``` e ```mkdir bowtie2```. Depois disso, já podemos rodar o comando:

```
bowtie2-build \
    --large-index \
    --threads 24 \
    /labgenomaarea2/valentina.pavelecini/EHI/Megahit/coassembly/final.contigs.fa \
    /labgenomaarea2/valentina.pavelecini/EHI/bowtie2/3.2.bowtie2.contigs \
    &> /labgenomaarea2/valentina.pavelecini/EHI/bowtie2/bowtie2contigs.log
```

Em que ```3.2``` se refere á etapa da pipeline do EHI, ```bowtie2``` ao programa usado e ```contigs``` ao conteúdo.

Terminada a etapa baixei o log pro computador:

```
scp -J valentina.pavelecini@marfim.lad.pucrs.br `
valentina.pavelecini@pantanal.lad.pucrs.br:/labgenomaarea2/valentina.pavelecini/EHI/bowtie2/bowtie2contigs.log `
C:\Users\labgenoma\Downloads\
```

________________________________________

Depois de criar o índice, iremos mapear os reads metagenômicos contra o coassembly

```
# Map reads to assembly using Bowtie2
bowtie2 \
    --time \
    --threads {threads} \
    -x {input.contigs} \
    -1 {input.r1} \
    -2 {input.r2} \
| samtools sort -@ {threads} -o {output}
```

Samtools é necessário, então baixamos com ```conda install -c bioconda bowtie2```. O comando final, no nosso caso, fica assim:

### RF-2-B:
```
bowtie2 \
    --time \
    --threads 24 \
    -x /labgenomaarea2/valentina.pavelecini/EHI/bowtie2/3.2.bowtie2.contigs \
    -1 /labgenomaarea2/valentina.pavelecini/EHI/filtrados/TF-2587-RF-2-B_S2_L001_R1.fastq.gz \
    -2 /labgenomaarea2/valentina.pavelecini/EHI/filtrados/TF-2587-RF-2-B_S2_L001_R2.fastq.gz \
| samtools sort -@ 24 \
    -o /labgenomaarea2/valentina.pavelecini/EHI/bowtie2/mapping/RF-2-B.sorted.bam \
    &> /labgenomaarea2/valentina.pavelecini/EHI/bowtie2/mapping/RF-2-B-sorted-bam.log
```

Em que:
- ```bowtie2 ``` = alinha/mapeia as reads contra os contigs do coassembly
- ```--time``` = mostra quanto tempo o Bowtie2 levou.
- ```--threads 24``` = usa os 24 CPUs que você reservou.
- ```-x``` = indica o prefixo do índice Bowtie2. Ao indicar apenas o prefixo, ele puxa todos os contigs.
- ```-1``` = arquivo R1 da amostra filtrada
- ```-2``` = arquivo R2 da amostra filtrada
```|``` = PIPE, pega a saída SAM gerada até aqui pelo bowtie2 e manda diretamente para o samtools.
```samtools sort``` = alinha a saída SAM em um arquivo BAM ordenado.
```-o``` = define onde salvar o BAM.

Output:
```
[WARNING] Failed to launch x86-64-v3 version, staying with default
[WARNING] Failed to launch x86-64-v3 version, staying with default
Time loading reference: 00:00:00
Time loading forward index: 00:00:00
Time loading mirror index: 00:00:00
Multiseed full-index search: 00:16:17
41834992 reads; of these:
  41834992 (100.00%) were paired; of these:
    25419428 (60.76%) aligned concordantly 0 times
    14296986 (34.17%) aligned concordantly exactly 1 time
    2118578 (5.06%) aligned concordantly >1 times
    ----
    25419428 pairs aligned concordantly 0 times; of these:
      599396 (2.36%) aligned discordantly 1 time
    ----
    24820032 pairs aligned 0 times concordantly or discordantly; of these:
      49640064 mates make up the pairs; of these:
        48709722 (98.13%) aligned 0 times
        547907 (1.10%) aligned exactly 1 time
        382435 (0.77%) aligned >1 times
41.78% overall alignment rate
Time searching: 00:16:17
Overall time: 00:16:17
```

Samtools flasgstat ``` samtools flagstat /labgenomaarea2/valentina.pavelecini/EHI/bowtie2/mapping/RF-2-B.sorted.bam``` output:
```
samtools flagstat /labgenomaarea2/valentina.pavelecini/EHI/bowtie2/mapping/RF-2-B.sorted.bam
83669984 + 0 in total (QC-passed reads + QC-failed reads)
83669984 + 0 primary
0 + 0 secondary
0 + 0 supplementary
0 + 0 duplicates
0 + 0 primary duplicates
34960262 + 0 mapped (41.78% : N/A)
34960262 + 0 primary mapped (41.78% : N/A)
83669984 + 0 paired in sequencing
41834992 + 0 read1
41834992 + 0 read2
32831128 + 0 properly paired (39.24% : N/A)
34409172 + 0 with itself and mate mapped
551090 + 0 singletons (0.66% : N/A)
320474 + 0 with mate mapped to a different chr
263700 + 0 with mate mapped to a different chr (mapQ>=5)
```

### PM-1-A
```
bowtie2 \
    --time \
    --threads 24 \
    -x /labgenomaarea2/valentina.pavelecini/EHI/bowtie2/3.2.bowtie2.contigs \
    -1 /labgenomaarea2/valentina.pavelecini/EHI/filtrados/TF-2587-PM-1-A_R1.fastq.gz \
    -2 /labgenomaarea2/valentina.pavelecini/EHI/filtrados/TF-2587-PM-1-A_R2.fastq.gz \
| samtools sort -@ 24 \
    -o /labgenomaarea2/valentina.pavelecini/EHI/bowtie2/mapping/PM-1-A.sorted.bam \
    &> /labgenomaarea2/valentina.pavelecini/EHI/bowtie2/mapping/PM-1-A-sorted-bam.log
```

Output:
```
[WARNING] Failed to launch x86-64-v3 version, staying with default
[WARNING] Failed to launch x86-64-v3 version, staying with default
Time loading reference: 00:00:00
Time loading forward index: 00:00:00
Time loading mirror index: 00:00:00
Multiseed full-index search: 00:01:41
6442594 reads; of these:
  6442594 (100.00%) were paired; of these:
    5283872 (82.01%) aligned concordantly 0 times
    1035222 (16.07%) aligned concordantly exactly 1 time
    123500 (1.92%) aligned concordantly >1 times
    ----
    5283872 pairs aligned concordantly 0 times; of these:
      30529 (0.58%) aligned discordantly 1 time
    ----
    5253343 pairs aligned 0 times concordantly or discordantly; of these:
      10506686 mates make up the pairs; of these:
        10443832 (99.40%) aligned 0 times
        45492 (0.43%) aligned exactly 1 time
        17362 (0.17%) aligned >1 times
18.95% overall alignment rate
Time searching: 00:01:42
Overall time: 00:01:42
```

Samtools flasgstat ``` samtools flagstat /labgenomaarea2/valentina.pavelecini/EHI/bowtie2/mapping/PM-1-A.sorted.bam``` output:
```
12885188 + 0 in total (QC-passed reads + QC-failed reads)
12885188 + 0 primary
0 + 0 secondary
0 + 0 supplementary
0 + 0 duplicates
0 + 0 primary duplicates
2441356 + 0 mapped (18.95% : N/A)
2441356 + 0 primary mapped (18.95% : N/A)
12885188 + 0 paired in sequencing
6442594 + 0 read1
6442594 + 0 read2
2317444 + 0 properly paired (17.99% : N/A)
2392714 + 0 with itself and mate mapped
48642 + 0 singletons (0.38% : N/A)
15798 + 0 with mate mapped to a different chr
12738 + 0 with mate mapped to a different chr (mapQ>=5)
```

### RF-1-B
```
bowtie2 \
    --time \
    --threads 24 \
    -x /labgenomaarea2/valentina.pavelecini/EHI/bowtie2/3.2.bowtie2.contigs \
    -1 /labgenomaarea2/valentina.pavelecini/EHI/filtrados/TF-2587-RF-1-B_S1_L001_R1.fastq.gz \
    -2 /labgenomaarea2/valentina.pavelecini/EHI/filtrados/TF-2587-RF-1-B_S1_L001_R2.fastq.gz \
| samtools sort -@ 24 \
    -o /labgenomaarea2/valentina.pavelecini/EHI/bowtie2/mapping/RF-1-B.sorted.bam \
    &> /labgenomaarea2/valentina.pavelecini/EHI/bowtie2/mapping/RF-1-B-sorted-bam.log
```

Output:
```
[WARNING] Failed to launch x86-64-v3 version, staying with default
[WARNING] Failed to launch x86-64-v3 version, staying with default
Time loading reference: 00:00:00
Time loading forward index: 00:00:00
Time loading mirror index: 00:00:00
Multiseed full-index search: 00:11:09
26644982 reads; of these:
  26644982 (100.00%) were paired; of these:
    15854884 (59.50%) aligned concordantly 0 times
    9425001 (35.37%) aligned concordantly exactly 1 time
    1365097 (5.12%) aligned concordantly >1 times
    ----
    15854884 pairs aligned concordantly 0 times; of these:
      294379 (1.86%) aligned discordantly 1 time
    ----
    15560505 pairs aligned 0 times concordantly or discordantly; of these:
      31121010 mates make up the pairs; of these:
        30617604 (98.38%) aligned 0 times
        308117 (0.99%) aligned exactly 1 time
        195289 (0.63%) aligned >1 times
42.55% overall alignment rate
Time searching: 00:11:09
Overall time: 00:11:09
```

Samtools flasgstat ```samtools flagstat /labgenomaarea2/valentina.pavelecini/EHI/bowtie2/mapping/RF-1-B.sorted.bam``` output:
```
53289964 + 0 in total (QC-passed reads + QC-failed reads)
53289964 + 0 primary
0 + 0 secondary
0 + 0 supplementary
0 + 0 duplicates
0 + 0 primary duplicates
22672360 + 0 mapped (42.55% : N/A)
22672360 + 0 primary mapped (42.55% : N/A)
53289964 + 0 paired in sequencing
26644982 + 0 read1
26644982 + 0 read2
21580196 + 0 properly paired (40.50% : N/A)
22359520 + 0 with itself and mate mapped
312840 + 0 singletons (0.59% : N/A)
181262 + 0 with mate mapped to a different chr
150208 + 0 with mate mapped to a different chr (mapQ>=5)
```

## 14/10/2026

### PM-5-A

```
bowtie2 \
    --time \
    --threads 24 \
    -x /labgenomaarea2/valentina.pavelecini/EHI/bowtie2/3.2.bowtie2.contigs \
    -1 /labgenomaarea2/valentina.pavelecini/EHI/filtrados/TF-2587-PM-5-A_S7_L001_R1.fastq.gz \
    -2 /labgenomaarea2/valentina.pavelecini/EHI/filtrados/TF-2587-PM-5-A_S7_L001_R2.fastq.gz \
| samtools sort -@ 24 \
    -o /labgenomaarea2/valentina.pavelecini/EHI/bowtie2/mapping/PM-5-A.sorted.bam \
    &> /labgenomaarea2/valentina.pavelecini/EHI/bowtie2/mapping/PM-5-A-sorted-bam.log
```

Output:
```
[WARNING] Failed to launch x86-64-v3 version, staying with default
[WARNING] Failed to launch x86-64-v3 version, staying with default
Time loading reference: 00:00:01
Time loading forward index: 00:00:02
Time loading mirror index: 00:00:01
Multiseed full-index search: 00:02:29
9798845 reads; of these:
  9798845 (100.00%) were paired; of these:
    7353724 (75.05%) aligned concordantly 0 times
    2234758 (22.81%) aligned concordantly exactly 1 time
    210363 (2.15%) aligned concordantly >1 times
    ----
    7353724 pairs aligned concordantly 0 times; of these:
      111147 (1.51%) aligned discordantly 1 time
    ----
    7242577 pairs aligned 0 times concordantly or discordantly; of these:
      14485154 mates make up the pairs; of these:
        14324395 (98.89%) aligned 0 times
        110267 (0.76%) aligned exactly 1 time
        50492 (0.35%) aligned >1 times
26.91% overall alignment rate
Time searching: 00:02:33
Overall time: 00:02:33
```

Samtools flasgstat ```samtools flagstat /labgenomaarea2/valentina.pavelecini/EHI/bowtie2/mapping/PM-5-A.sorted.bam``` output:
```
19597690 + 0 in total (QC-passed reads + QC-failed reads)
19597690 + 0 primary
0 + 0 secondary
0 + 0 supplementary
0 + 0 duplicates
0 + 0 primary duplicates
5273295 + 0 mapped (26.91% : N/A)
5273295 + 0 primary mapped (26.91% : N/A)
19597690 + 0 paired in sequencing
9798845 + 0 read1
9798845 + 0 read2
4890242 + 0 properly paired (24.95% : N/A)
5159434 + 0 with itself and mate mapped
113861 + 0 singletons (0.58% : N/A)
45822 + 0 with mate mapped to a different chr
36576 + 0 with mate mapped to a different chr (mapQ>=5)
```


### RF-5-B
```
bowtie2 \
    --time \
    --threads 24 \
    -x /labgenomaarea2/valentina.pavelecini/EHI/bowtie2/3.2.bowtie2.contigs \
    -1 /labgenomaarea2/valentina.pavelecini/EHI/filtrados/TF-2587-RF-5-B_S4_L001_R1.fastq.gz \
    -2 /labgenomaarea2/valentina.pavelecini/EHI/filtrados/TF-2587-RF-5-B_S4_L001_R2.fastq.gz \
| samtools sort -@ 24 \
    -o /labgenomaarea2/valentina.pavelecini/EHI/bowtie2/mapping/RF-5-B.sorted.bam \
    &> /labgenomaarea2/valentina.pavelecini/EHI/bowtie2/mapping/RF-5-B-sorted-bam.log
```

Output:
```
[WARNING] Failed to launch x86-64-v3 version, staying with default
[WARNING] Failed to launch x86-64-v3 version, staying with default
Time loading reference: 00:00:00
Time loading forward index: 00:00:01
Time loading mirror index: 00:00:00
Multiseed full-index search: 00:08:24
25206565 reads; of these:
  25206565 (100.00%) were paired; of these:
    15943828 (63.25%) aligned concordantly 0 times
    8225994 (32.63%) aligned concordantly exactly 1 time
    1036743 (4.11%) aligned concordantly >1 times
    ----
    15943828 pairs aligned concordantly 0 times; of these:
      341813 (2.14%) aligned discordantly 1 time
    ----
    15602015 pairs aligned 0 times concordantly or discordantly; of these:
      31204030 mates make up the pairs; of these:
        30718810 (98.45%) aligned 0 times
        293262 (0.94%) aligned exactly 1 time
        191958 (0.62%) aligned >1 times
39.07% overall alignment rate
Time searching: 00:08:25
Overall time: 00:08:25
```

Samtools flasgstat ```samtools flagstat /labgenomaarea2/valentina.pavelecini/EHI/bowtie2/mapping/RF-5-B.sorted.bam``` output:
```
50413130 + 0 in total (QC-passed reads + QC-failed reads)
50413130 + 0 primary
0 + 0 secondary
0 + 0 supplementary
0 + 0 duplicates
0 + 0 primary duplicates
19694320 + 0 mapped (39.07% : N/A)
19694320 + 0 primary mapped (39.07% : N/A)
50413130 + 0 paired in sequencing
25206565 + 0 read1
25206565 + 0 read2
18525474 + 0 properly paired (36.75% : N/A)
19367590 + 0 with itself and mate mapped
326730 + 0 singletons (0.65% : N/A)
160770 + 0 with mate mapped to a different chr
133510 + 0 with mate mapped to a different chr (mapQ>=5)
```

### RF-4-B
```
bowtie2 \
    --time \
    --threads 24 \
    -x /labgenomaarea2/valentina.pavelecini/EHI/bowtie2/3.2.bowtie2.contigs \
    -1 /labgenomaarea2/valentina.pavelecini/EHI/filtrados/TF-2587-RF-4-B_S3_L001_R1.fastq.gz \
    -2 /labgenomaarea2/valentina.pavelecini/EHI/filtrados/TF-2587-RF-4-B_S3_L001_R2.fastq.gz \
| samtools sort -@ 24 \
    -o /labgenomaarea2/valentina.pavelecini/EHI/bowtie2/mapping/RF-4-B.sorted.bam \
    &> /labgenomaarea2/valentina.pavelecini/EHI/bowtie2/mapping/RF-4-B-sorted-bam.log
```

Output:
```
[WARNING] Failed to launch x86-64-v3 version, staying with default
[WARNING] Failed to launch x86-64-v3 version, staying with default
Time loading reference: 00:00:00
Time loading forward index: 00:00:00
Time loading mirror index: 00:00:00
Multiseed full-index search: 00:03:31
9897059 reads; of these:
  9897059 (100.00%) were paired; of these:
    5633963 (56.93%) aligned concordantly 0 times
    3720974 (37.60%) aligned concordantly exactly 1 time
    542122 (5.48%) aligned concordantly >1 times
    ----
    5633963 pairs aligned concordantly 0 times; of these:
      131887 (2.34%) aligned discordantly 1 time
    ----
    5502076 pairs aligned 0 times concordantly or discordantly; of these:
      11004152 mates make up the pairs; of these:
        10803650 (98.18%) aligned 0 times
        119056 (1.08%) aligned exactly 1 time
        81446 (0.74%) aligned >1 times
45.42% overall alignment rate
Time searching: 00:03:32
Overall time: 00:03:32
```

Samtools flasgstat ```samtools flagstat /labgenomaarea2/valentina.pavelecini/EHI/bowtie2/mapping/RF-4-B.sorted.bam``` output:
```
19794118 + 0 in total (QC-passed reads + QC-failed reads)
19794118 + 0 primary
0 + 0 secondary
0 + 0 supplementary
0 + 0 duplicates
0 + 0 primary duplicates
8990468 + 0 mapped (45.42% : N/A)
8990468 + 0 primary mapped (45.42% : N/A)
19794118 + 0 paired in sequencing
9897059 + 0 read1
9897059 + 0 read2
8526192 + 0 properly paired (43.07% : N/A)
8873676 + 0 with itself and mate mapped
116792 + 0 singletons (0.59% : N/A)
73924 + 0 with mate mapped to a different chr
60899 + 0 with mate mapped to a different chr (mapQ>=5)
```

________________________________________________________________________________

Assim, finalizamos o mapeamento dos reads metagenômicos contra o coassembly. Utilizando CoverM, podemos gerar dados de cobertura do assembly (ou seja, a quantidade de genomas do assembly) que utilizaremos para passos futuros.

Comando geral:
```
coverm genome \
      -b {input.bam} \
      --genome-fasta-files {input.contigs} \
      -m relative_abundance \
      -t {threads} \
      --min-covered-fraction 0 \
      > {output.coverm}
```
Em que:
- ```coverm genome``` = calcula cobertura e abundância de genomas.
- ```-b```	= indica o arquivo BAM do mapeamento.
- ```--genome-fasta-files``` = recebe os arquivos FASTA com os os genomas a avaliar.
- ```-m relative_abundance``` = calcula a abundância relativa.
- ```-t```	= número de threads.
- ```--min-covered-fraction 0``` = define em zero o limite mínimo de fração coberta para incluir um genoma no cálculo.
- ```>``` = redireciona a tabela de resultados para um arquivo.


Tem mais um comando nessa etapa, que é:
```
#Run coverm for the eukaryotic assessment pipeline
coverm genome \
      -s - \
      -b {input.bam} \
      -m relative_abundance count mean covered_fraction \
      -t {threads} \
      --min-covered-fraction 0 \
      > {output.euk}
```

Em que:
- ```-s``` = comando específico para a avaliação eucariótica.


Vamos começar instalando o coverm com ```conda install -c bioconda coverM```. É importante observar que aparentemente essa etapa pode ocorrer depois do binning, por isso vamos criar um diretório para os resultados com ```mkdir coverM-prebinning```. Também precisamos de uma pasta para os resultados do segundo comando e criamos com ```mkdir eukaryotic-assessment```. Além disso, como utilizaremos ```final.contigs.fa```, o resultado não será uma tabela de abundância individual de cada contig (genoma), e sim uma estimativa do quanto % cada procarioto representa na amostra, e por isso não apresentará a fielmente composição de uma comunidade microbiana. Uma alternativa é usar o samtools:
```
samtools coverage \
    /labgenomaarea2/valentina.pavelecini/EHI/bowtie2/mapping/PM-1-A.sorted.bam \
    > /labgenomaarea2/valentina.pavelecini/EHI/coverM/PM-1-A.contig_coverage.tsv
```

Mas iremos pensar nessa alternativa depois. Vamos primeiro rodar o coverM em cada amostra:

### PM-1-A

```
coverm genome \
    -b /labgenomaarea2/valentina.pavelecini/EHI/bowtie2/mapping/PM-1-A.sorted.bam \
    --genome-fasta-files /labgenomaarea2/valentina.pavelecini/EHI/Megahit/coassembly/final.contigs.fa \
    -m relative_abundance \
    -t 24 \
    --min-covered-fraction 0 \
    > /labgenomaarea2/valentina.pavelecini/EHI/coverM-prebinning/PM-1-A.coverm.tsv
```

Output:
```
[2026-10-14T13:18:58Z INFO  bird_tool_utils::clap_utils] CoverM version 0.8.0
[2026-10-14T13:18:58Z INFO  coverm] Using min-covered-fraction 0%
[2026-10-14T13:18:58Z INFO  coverm::genome] Of 63170 reference IDs, 63170 were assigned to a genome and 0 were not
[2026-10-14T13:19:05Z INFO  coverm::genome] In sample 'PM-1-A.sorted', found 2441356 reads mapped out of 12885188 total (18.95%)
```

### RF-1-B

```
coverm genome \
    -b /labgenomaarea2/valentina.pavelecini/EHI/bowtie2/mapping/RF-1-B.sorted.bam \
    --genome-fasta-files /labgenomaarea2/valentina.pavelecini/EHI/Megahit/coassembly/final.contigs.fa \
    -m relative_abundance \
    -t 24 \
    --min-covered-fraction 0 \
    > /labgenomaarea2/valentina.pavelecini/EHI/coverM-prebinning/RF-1-B.coverm.tsv
```

Output:
```
[2026-10-14T13:45:02Z INFO  bird_tool_utils::clap_utils] CoverM version 0.8.0
[2026-10-14T13:45:02Z INFO  coverm] Using min-covered-fraction 0%
[2026-10-14T13:45:02Z INFO  coverm::genome] Of 63170 reference IDs, 63170 were assigned to a genome and 0 were not
[2026-10-14T13:45:25Z INFO  coverm::genome] In sample 'RF-1-B.sorted', found 22672360 reads mapped out of 53289964 total (42.55%)
```

### RF-5-B

```
coverm genome \
    -b /labgenomaarea2/valentina.pavelecini/EHI/bowtie2/mapping/RF-5-B.sorted.bam \
    --genome-fasta-files /labgenomaarea2/valentina.pavelecini/EHI/Megahit/coassembly/final.contigs.fa \
    -m relative_abundance \
    -t 24 \
    --min-covered-fraction 0 \
    > /labgenomaarea2/valentina.pavelecini/EHI/coverM-prebinning/RF-5-B.coverm.tsv
```

Output:
```
[2026-10-14T13:47:56Z INFO  bird_tool_utils::clap_utils] CoverM version 0.8.0
[2026-10-14T13:47:56Z INFO  coverm] Using min-covered-fraction 0%
[2026-10-14T13:47:56Z INFO  coverm::genome] Of 63170 reference IDs, 63170 were assigned to a genome and 0 were not
[2026-10-14T13:48:03Z INFO  coverm::genome] In sample 'RF-5-B.sorted', found 19694320 reads mapped out of 50413130 total (39.07%)
```

### RF-2-B

```
coverm genome \
    -b /labgenomaarea2/valentina.pavelecini/EHI/bowtie2/mapping/RF-2-B.sorted.bam \
    --genome-fasta-files /labgenomaarea2/valentina.pavelecini/EHI/Megahit/coassembly/final.contigs.fa \
    -m relative_abundance \
    -t 24 \
    --min-covered-fraction 0 \
    > /labgenomaarea2/valentina.pavelecini/EHI/coverM-prebinning/RF-2-B.coverm.tsv
```

Output:
```
[2026-10-14T13:51:08Z INFO  bird_tool_utils::clap_utils] CoverM version 0.8.0
[2026-10-14T13:51:08Z INFO  coverm] Using min-covered-fraction 0%
[2026-10-14T13:51:08Z INFO  coverm::genome] Of 63170 reference IDs, 63170 were assigned to a genome and 0 were not
[2026-10-14T13:51:44Z INFO  coverm::genome] In sample 'RF-2-B.sorted', found 34960262 reads mapped out of 83669984 total (41.78%)
```


### RF-4-B

```
coverm genome \
    -b /labgenomaarea2/valentina.pavelecini/EHI/bowtie2/mapping/RF-4-B.sorted.bam \
    --genome-fasta-files /labgenomaarea2/valentina.pavelecini/EHI/Megahit/coassembly/final.contigs.fa \
    -m relative_abundance \
    -t 24 \
    --min-covered-fraction 0 \
    > /labgenomaarea2/valentina.pavelecini/EHI/coverM-prebinning/RF-4-A.coverm.tsv
```

Output:
```
[2026-10-14T14:57:34Z INFO  bird_tool_utils::clap_utils] CoverM version 0.8.0
[2026-10-14T14:57:34Z INFO  coverm] Using min-covered-fraction 0%
[2026-10-14T14:57:34Z INFO  coverm::genome] Of 63170 reference IDs, 63170 were assigned to a genome and 0 were not
[2026-10-14T14:57:37Z INFO  coverm::genome] In sample 'RF-4-B.sorted', found 8990468 reads mapped out of 19794118 total (45.42%)
```

_* Não consegui fazer funcionar a etapa do eukaryotic assessment: não conseguiu identificar um contig específico e na tentativa de consertar não deixa combinar -s (FASTA de referência) com -b:_
```
[2026-10-14T13:31:57Z INFO  bird_tool_utils::clap_utils] CoverM version 0.8.0
[2026-10-14T13:31:57Z INFO  coverm] Using min-covered-fraction 0%

thread 'main' (2043762) panicked at src/genome.rs:802:86:
Contig name k141_455344 does not contain split symbol, so cannot determine which genome it belongs to
note: run with RUST_BACKTRACE=1 environment variable to display a backtrace
```
```
error: the argument '--reference <reference>...' cannot be used with '--bam-files <bam-files>...'

Usage: coverm genome --single-genome --reference <reference>... --methods <methods>... --threads <threads> --min-covered-fraction <min-covered-fraction>

For more information, try '--help'.
```

_____________________________________________________________________________

# Ensemble Binning

Nesta etapa, iremos agrupar sequências metagenômicas pelo seu organismo de origem, ou seja, agrupar contigs de um assembly metagenômico em supostos genomas bacterianos. Há muitos softwares que fazem essa etapa, e o site do EHI recomenda uma abordagem em que múltiplos algoritmos são usados, e uma etapa de refinamento agrupa toda a informação gerada pra criar um agrupamento de consenso. Por isso, haverá 3 etapas de agrupamento usando 3 diferentes softwares (Maxbin, Metabat, e CONCOCT), e uma etapa adicional de refinamento.

## 16/10/2026

## Maxbin

O comando genérico do Maxbin é: 
```
# summarise contig depths
jgi_summarize_bam_contig_depths \
    --outputDepth {params.outdir}/mb2_master_depth.txt \
    --noIntraDepthVariance \
    {input.bam}

#calculate total numper of columns
A=($(head -n 1 {params.outdir}/mb2_master_depth.txt))
N=${{#A[*]}}

# split the contig depth file into multiple files
if [ -f {params.outdir}/mb2_abund_list.txt ]; then rm {params.outdir}/mb2_abund_list.txt; fi
for i in $(seq 4 $N); do
    sample=$(head -n 1 {params.outdir}/mb2_master_depth.txt | cut -f $i)
    grep -v totalAvgDepth {params.outdir}/mb2_master_depth.txt | cut -f 1,$i > {params.outdir}/mb2_${{sample%.*}}.txt
    if [[ {params.outdir} == /* ]]; then
        echo {params.outdir}/mb2_${{sample%.*}}.txt >> {params.outdir}/mb2_abund_list.txt
    else
        echo {params.outdir}/mb2_${{sample%.*}}.txt >> {params.outdir}/mb2_abund_list.txt
    fi
done

# Run maxbin2
run_MaxBin.pl \
    -contig {input.contigs} \
    -markerset 107 \
    -thread {threads} \
    -min_contig_length 1500 \
  -out {params.outdir}/maxbin2_out/bin \
  -abund_list {params.outdir}/mb2_abund_list.txt

mkdir -p {params.outdir}/maxbin2_bins
for i in {params.outdir}/maxbin2_out/*.fasta;
    do mv $i {params.outdir}/maxbin2_bins/$(basename ${{i/.fasta/.fa}});
done
```

Começamos instalando os softwares com ```conda install -c bioconda maxbin2 metabat2``` e criando uma pasta para os outputs do maxbin com ```mkdir maxbin```. Também abrimos uma janela no tmux para essa etapa com ```tmux new -s maxbin``` e pedimos ```srun -N 1 -n 1 -c 24 -t 6:00:00 --pty bash -i```. Em seguida executaremos a primeira parte do comando:
```
# summarise contig depths
jgi_summarize_bam_contig_depths \
    --outputDepth {params.outdir}/mb2_master_depth.txt \
    --noIntraDepthVariance \
    {input.bam}
```
Em que:
- ```jgi_summarize_bam_contig_depths``` = ferramenta do conjunto MetaBAT2 que resume a cobertura dos contigs a partir dos alinhamentos presentes nos BAMs.
- ```--outputDepth``` = define o arquivo de saída com a matriz de profundidade. No caso, ```mb2_master_depth.txt```.
- ```--noIntraDepthVariance``` = desativa o cálculo da variância da profundidade dentro de cada contig.
- ```{input.bam}``` = os alinhamentos que permitem estimar a cobertura de cada contig em cada amostra.

Essa etapa transforma os alinhamentos dos reads (.bam) em estimativas de cobertura por contig. O resultado é o arquivo ```mb2_master_depth.txt```, que contém uma linha por contig (genoma) e colunas com informações como contigName (identificador do contig), contigLen (comprimento do contig), totalAvgDepth (profundidade média total estimada), colunas das amostras (profundidade de cobertura do contig em cada amostra). MaxBin2 utiliza esse arquivo na reconstrução dos bins metagenômicos.

O comando final será:

```
jgi_summarize_bam_contig_depths \
    --outputDepth /labgenomaarea2/valentina.pavelecini/EHI/maxbin/mb2_master_depth.txt \
    --noIntraDepthVariance \
    /labgenomaarea2/valentina.pavelecini/EHI/bowtie2/mapping/PM-1-A.sorted.bam \
    /labgenomaarea2/valentina.pavelecini/EHI/bowtie2/mapping/PM-5-A.sorted.bam \
    /labgenomaarea2/valentina.pavelecini/EHI/bowtie2/mapping/RF-1-B.sorted.bam \
    /labgenomaarea2/valentina.pavelecini/EHI/bowtie2/mapping/RF-2-B.sorted.bam \
    /labgenomaarea2/valentina.pavelecini/EHI/bowtie2/mapping/RF-4-B.sorted.bam \
    /labgenomaarea2/valentina.pavelecini/EHI/bowtie2/mapping/RF-5-B.sorted.bam
```

Output:
```
Output depth matrix to /labgenomaarea2/valentina.pavelecini/EHI/maxbin/mb2_master_depth.txt
Calculating intra contig depth variance
Output matrix to /labgenomaarea2/valentina.pavelecini/EHI/maxbin/mb2_master_depth.txt
Opening 6 bams
Consolidating headers
Processing bam files
Thread 0 finished: PM-1-A.sorted.bam with 12885188 reads and 2048443 readsWellMapped
Thread 4 finished: RF-4-B.sorted.bam with 19794118 reads and 8079267 readsWellMapped
Thread 1 finished: PM-5-A.sorted.bam with 19597690 reads and 4521196 readsWellMapped
Thread 2 finished: RF-1-B.sorted.bam with 53289964 reads and 20222034 readsWellMapped
Thread 5 finished: RF-5-B.sorted.bam with 50413130 reads and 17442617 readsWellMapped
Thread 3 finished: RF-2-B.sorted.bam with 83669984 reads and 30914560 readsWellMapped
Creating depth matrix file: /labgenomaarea2/valentina.pavelecini/EHI/maxbin/mb2_master_depth.txt
Closing most bam files
Closing last bam file
Finished
```

_______________________________________________________________________

Próxima etapa é só um check pra ver se tem o número de colunas esperado em ```mb2_master_depth.txt``` (contigName, contigLen, totalAvgDepth, e mais 6 colunas pra cada amostra), que são 9.


```
#calculate total numper of columns
A=($(head -n 1 {params.outdir}/mb2_master_depth.txt))
N=${{#A[*]}}
```

Que fica:

```
A=($(head -n 1 /labgenomaarea2/valentina.pavelecini/EHI/maxbin/mb2_master_depth.txt))
N=${#A[*]}
```

Output de ```echo $N```: 9

_______________________________________________________________________

Próxima etapa reorganiza os dados de ```mb2_masterdepth.txt``` (especificamente os da coluna 4 a 9, que correspondem aos das amostras) em um arquivo por amostra e prepara a lista necessária para executar o MaxBin2.

```
# split the contig depth file into multiple files
if [ -f {params.outdir}/mb2_abund_list.txt ]; then rm {params.outdir}/mb2_abund_list.txt; fi
for i in $(seq 4 $N); do
    sample=$(head -n 1 {params.outdir}/mb2_master_depth.txt | cut -f $i)
    grep -v totalAvgDepth {params.outdir}/mb2_master_depth.txt | cut -f 1,$i > {params.outdir}/mb2_${{sample%.*}}.txt
    if [[ {params.outdir} == /* ]]; then
        echo {params.outdir}/mb2_${{sample%.*}}.txt >> {params.outdir}/mb2_abund_list.txt
    else
        echo {params.outdir}/mb2_${{sample%.*}}.txt >> {params.outdir}/mb2_abund_list.txt
    fi
done
```
Em que:
- ```if [ -f /labgenomaarea2/valentina.pavelecini/EHI/maxbin/mb2_abund_list.txt ]; then rm /labgenomaarea2/valentina.pavelecini/EHI/maxbin/mb2_abund_list.txt fi``` = Verifica se mb2_abund_list.txt já existe e remove-o para criar uma lista nova se já existir.
- ```for i in $(seq 4 $N); do sample=$(head -n 1 /labgenomaarea2/valentina.pavelecini/EHI/maxbin/mb2_master_depth.txt | cut -f $i)``` = percorre da linha 4 á última e extrai o nome da amostra correspondente à coluna atual.
- ```grep -v totalAvgDepth {params.outdir}/mb2_master_depth.txt | cut -f 1,$i > {params.outdir}/mb2_${{sample%.*}}.txt``` = remove a linha do cabeçalho, seleciona apenas a primeira coluna, com os identificadores dos contigs, e a coluna de profundidade da amostra atual, grava os dados no arquivo de saída correspondente, e remove a extensão a partir do último ponto. Assim, PM-1-A.sorted.bam vira PM-1-A.sorted, e o arquivo criado recebe o nome mb2_PM-1-A.sorted.txt. Isso acontece pra cada uma das seis amostras.
- ```if [[ {params.outdir} == /* ]]; then echo {params.outdir}/mb2_${{sample%.*}}.txt >> {params.outdir}/mb2_abund_list.txt else echo {params.outdir}/mb2_${{sample%.*}}.txt >> {params.outdir}/mb2_abund_list.txt fi``` = Adiciona o caminho completo de cada arquivo à lista mb2_abund_list.txt. O >> acrescenta uma linha ao arquivo.

```
if [ -f /labgenomaarea2/valentina.pavelecini/EHI/maxbin/mb2_abund_list.txt ]; then rm /labgenomaarea2/valentina.pavelecini/EHI/maxbin/mb2_abund_list.txt; fi
for i in $(seq 4 $N); do
    sample=$(head -n 1 /labgenomaarea2/valentina.pavelecini/EHI/maxbin/mb2_master_depth.txt | cut -f $i)
    grep -v totalAvgDepth /labgenomaarea2/valentina.pavelecini/EHI/maxbin/mb2_master_depth.txt | cut -f 1,$i > /labgenomaarea2/valentina.pavelecini/EHI/maxbin/mb2_${sample%.*}.txt
    if [[ /labgenomaarea2/valentina.pavelecini/EHI/maxbin == /* ]]; then
        echo /labgenomaarea2/valentina.pavelecini/EHI/maxbin/mb2_${sample%.*}.txt >> /labgenomaarea2/valentina.pavelecini/EHI/maxbin/mb2_abund_list.txt
    else
        echo /labgenomaarea2/valentina.pavelecini/EHI/maxbin/mb2_${sample%.*}.txt >> /labgenomaarea2/valentina.pavelecini/EHI/maxbin/mb2_abund_list.txt
    fi
done
```

Não tem output direto mas executando ```ls -lh /labgenomaarea2/valentina.pavelecini/EHI/maxbin/mb2_*.txt``` e ```cat /labgenomaarea2/valentina.pavelecini/EHI/maxbin/mb2_abund_list.txt```, respectivamente, verificamos que:
```
-rw-r--r-- 1 valentina.pavelecini labgenoma 1.1M Oct 16 09:37 /labgenomaarea2/valentina.pavelecini/EHI/maxbin/mb2_PM-1-A.sorted.txt
-rw-r--r-- 1 valentina.pavelecini labgenoma 1.1M Oct 16 09:37 /labgenomaarea2/valentina.pavelecini/EHI/maxbin/mb2_PM-5-A.sorted.txt
-rw-r--r-- 1 valentina.pavelecini labgenoma 1.2M Oct 16 09:37 /labgenomaarea2/valentina.pavelecini/EHI/maxbin/mb2_RF-1-B.sorted.txt
-rw-r--r-- 1 valentina.pavelecini labgenoma 1.2M Oct 16 09:37 /labgenomaarea2/valentina.pavelecini/EHI/maxbin/mb2_RF-2-B.sorted.txt
-rw-r--r-- 1 valentina.pavelecini labgenoma 1.2M Oct 16 09:37 /labgenomaarea2/valentina.pavelecini/EHI/maxbin/mb2_RF-4-B.sorted.txt
-rw-r--r-- 1 valentina.pavelecini labgenoma 1.2M Oct 16 09:37 /labgenomaarea2/valentina.pavelecini/EHI/maxbin/mb2_RF-5-B.sorted.txt
-rw-r--r-- 1 valentina.pavelecini labgenoma  420 Oct 16 09:37 /labgenomaarea2/valentina.pavelecini/EHI/maxbin/mb2_abund_list.txt
-rw-r--r-- 1 valentina.pavelecini labgenoma 4.1M Oct 16 09:18 /labgenomaarea2/valentina.pavelecini/EHI/maxbin/mb2_master_depth.txt
```
```
/labgenomaarea2/valentina.pavelecini/EHI/maxbin/mb2_PM-1-A.sorted.txt
/labgenomaarea2/valentina.pavelecini/EHI/maxbin/mb2_PM-5-A.sorted.txt
/labgenomaarea2/valentina.pavelecini/EHI/maxbin/mb2_RF-1-B.sorted.txt
/labgenomaarea2/valentina.pavelecini/EHI/maxbin/mb2_RF-2-B.sorted.txt
/labgenomaarea2/valentina.pavelecini/EHI/maxbin/mb2_RF-4-B.sorted.txt
/labgenomaarea2/valentina.pavelecini/EHI/maxbin/mb2_RF-5-B.sorted.txt
```

_____________________________________________________________________

Pra etapa de execução do Maxbin em si vamos criar um diretório para os outputs com ```mkdir maxbin_out```. O comando genérico é:
```
run_MaxBin.pl \
    -contig {input.contigs} \
    -markerset 107 \
    -thread 24 \
    -min_contig_length 1500 \
  -out {params.outdir}/maxbin2_out/bin \
  -abund_list {params.outdir}/mb2_abund_list.txt

mkdir -p {params.outdir}/maxbin2_bins
for i in {params.outdir}/maxbin2_out/*.fasta;
    do mv $i {params.outdir}/maxbin2_bins/$(basename ${{i/.fasta/.fa}});
done
```

O segundo bloco é de renomeação dos arquivos e será executado separadamente depois.
```
run_MaxBin.pl \
    -contig /labgenomaarea2/valentina.pavelecini/EHI/Megahit/coassembly/final.contigs.fa \
    -markerset 107 \
    -thread 24 \
    -min_contig_length 1500 \
    -out /labgenomaarea2/valentina.pavelecini/EHI/maxbin/maxbin_out/bin \
    -abund_list /labgenomaarea2/valentina.pavelecini/EHI/maxbin/mb2_abund_list.txt
```

Output:

```
========== Job finished ==========
Yielded 71 bins for contig (scaffold) file /labgenomaarea2/valentina.pavelecini/EHI/Megahit/coassembly/final.contigs.fa

Here are the output files for this run.
Please refer to the README file for further details.

Summary file: /labgenomaarea2/valentina.pavelecini/EHI/maxbin/maxbin_out/bin.summary
Genome abundance info file: /labgenomaarea2/valentina.pavelecini/EHI/maxbin/maxbin_out/bin.abundance
Marker counts: /labgenomaarea2/valentina.pavelecini/EHI/maxbin/maxbin_out/bin.marker
Marker genes for each bin: /labgenomaarea2/valentina.pavelecini/EHI/maxbin/maxbin_out/bin.marker_of_each_gene.tar.gz
Bin files: /labgenomaarea2/valentina.pavelecini/EHI/maxbin/maxbin_out/bin.001.fasta - /labgenomaarea2/valentina.pavelecini/EHI/maxbin/maxbin_out/bin.071.fasta
Unbinned sequences: /labgenomaarea2/valentina.pavelecini/EHI/maxbin/maxbin_out/bin.noclass


========== Elapsed Time ==========
0 hours 20 minutes and 51 seconds.
```

Agora o segundo bloco:
```
mkdir -p {params.outdir}/maxbin2_bins
for i in {params.outdir}/maxbin2_out/*.fasta;
    do mv $i {params.outdir}/maxbin2_bins/$(basename ${{i/.fasta/.fa}});
done
```
Que fica:
```
mkdir -p /labgenomaarea2/valentina.pavelecini/EHI/maxbin/maxbin2_bins

for i in /labgenomaarea2/valentina.pavelecini/EHI/maxbin/maxbin_out/*.fasta;
do
    mv $i /labgenomaarea2/valentina.pavelecini/EHI/maxbin/maxbin2_bins/$(basename ${i/.fasta/.fa})
done
```

_* Se pa eu tenha panguado em colocar a pasta como ```maxbin_out``` ao invés de ```maxbin2_out```, espero que não afete outras etapas_

_______________________________________________________________________

## Metabat

Essa parte tem só duas etapas. O comando genérico é:

```
# summarise contig depths
jgi_summarize_bam_contig_depths --outputDepth {params.outdir}/metabat_depth.txt {input.bam}

# Run metabat2
metabat2 \
     -i {input.contigs} \
     -a {params.outdir}/metabat_depth.txt \
     -o {params.outdir}/metabat2_bins/bin \
     -m 1500 \
     -t {threads} \
     --unbinned
```

O primeiro fica:
```
jgi_summarize_bam_contig_depths \
    --outputDepth /labgenomaarea2/valentina.pavelecini/EHI/maxbin/metabat_depth.txt \
    /labgenomaarea2/valentina.pavelecini/EHI/bowtie2/mapping/PM-1-A.sorted.bam \
    /labgenomaarea2/valentina.pavelecini/EHI/bowtie2/mapping/PM-5-A.sorted.bam \
    /labgenomaarea2/valentina.pavelecini/EHI/bowtie2/mapping/RF-1-B.sorted.bam \
    /labgenomaarea2/valentina.pavelecini/EHI/bowtie2/mapping/RF-2-B.sorted.bam \
    /labgenomaarea2/valentina.pavelecini/EHI/bowtie2/mapping/RF-4-B.sorted.bam \
    /labgenomaarea2/valentina.pavelecini/EHI/bowtie2/mapping/RF-5-B.sorted.bam
```

Output:

```
Output depth matrix to /labgenomaarea2/valentina.pavelecini/EHI/maxbin/metabat_depth.txt
Output matrix to /labgenomaarea2/valentina.pavelecini/EHI/maxbin/metabat_depth.txt
Opening 6 bams
Consolidating headers
Processing bam files
Thread 1 finished: PM-5-A.sorted.bam with 19597690 reads and 4521196 readsWellMapped
Thread 0 finished: PM-1-A.sorted.bam with 12885188 reads and 2048443 readsWellMapped
Thread 4 finished: RF-4-B.sorted.bam with 19794118 reads and 8079267 readsWellMapped
Thread 5 finished: RF-5-B.sorted.bam with 50413130 reads and 17442617 readsWellMapped
Thread 2 finished: RF-1-B.sorted.bam with 53289964 reads and 20222034 readsWellMapped
Thread 3 finished: RF-2-B.sorted.bam with 83669984 reads and 30914560 readsWellMapped
Creating depth matrix file: /labgenomaarea2/valentina.pavelecini/EHI/maxbin/metabat_depth.txt
Closing most bam files
Closing last bam file
Finished
```

E agora rodamos o Metabat em si. Primeiro criamos um diretório para receber esses outputs com ```mkdir metabat```, depois executamos:

```     
metabat2 \
    -i /labgenomaarea2/valentina.pavelecini/EHI/Megahit/coassembly/final.contigs.fa \
    -a /labgenomaarea2/valentina.pavelecini/EHI/maxbin/metabat_depth.txt \
    -o /labgenomaarea2/valentina.pavelecini/EHI/metabat/metabat2_bins/bin \
    -m 1500 \
    -t 24 \
    --unbinned
```

Output:
```
MetaBAT 2 (v2.12.1) using minContig 1500, minCV 1.0, minCVSum 1.0, maxP 95%, minS 60, and maxEdges 200.
102 bins (199036087 bases in total) formed.
```

_______________________________________________________________

## CONCOCT

Começamos criando um diretório específico para o CONCOCT com ```mkdir -p /labgenomaarea2/valentina.pavelecini/EHI/concoct```. Também precisamos baixar o CONCOCT com ```conda install -c bioconda CONCOCT``` A utilização deste software também está dividido em várias etapas.
```
#1 - Fragmentar a coassembly
cut_up_fasta.py {input.contigs} -c 10000 --merge_last -b {params.outdir}/assembly_10K.bed -o 0 > {params.outdir}/assembly_10K.fa

#2 - Calcular a cobertura dos fragmentos
concoct_coverage_table.py {params.outdir}/assembly_10K.bed {input.bam} > {params.outdir}/concoct_depth.txt

#3 - Executar o CONCOCT
concoct \
    -l 1500 \
    -t {threads} \
    --coverage_file {params.outdir}/concoct_depth.txt \
    --composition_file {params.outdir}/assembly_10K.fa \
    -b {params.outdir}

#4 - Reunir os fragmentos e reconstruir os bins
merge_cutup_clustering.py {params.outdir}/clustering_gt1500.csv > {params.outdir}/clustering_gt1500_merged.csv
mkdir -p {params.outdir}/concoct_bins
python {config[codedir]}/scripts/metawrap_split_concoct_bins.py {params.outdir}/clustering_gt1500_merged.csv {input.contigs} {params.outdir}/concoct_bins
```

_______________________________________________________________________

Começamos a etapa #1 - Fragmentar a coassembly
```
cut_up_fasta.py /labgenomaarea2/valentina.pavelecini/EHI/Megahit/coassembly/final.contigs.fa \
    -c 10000 \
    --merge_last \
    -b /labgenomaarea2/valentina.pavelecini/EHI/concoct/assembly_10K.bed \
    -o 0 \
    > /labgenomaarea2/valentina.pavelecini/EHI/concoct/assembly_10K.fa
```

Crou em /concoct ```assembly_10k.bed``` e ```assembly_10K.fa```


________________________________________________________________________

#2 - Calcular a cobertura dos fragmentos

```
concoct_coverage_table.py \
    /labgenomaarea2/valentina.pavelecini/EHI/concoct/assembly_10K.bed \
    /labgenomaarea2/valentina.pavelecini/EHI/bowtie2/mapping/PM-1-A.sorted.bam \
    /labgenomaarea2/valentina.pavelecini/EHI/bowtie2/mapping/PM-5-A.sorted.bam \
    /labgenomaarea2/valentina.pavelecini/EHI/bowtie2/mapping/RF-1-B.sorted.bam \
    /labgenomaarea2/valentina.pavelecini/EHI/bowtie2/mapping/RF-2-B.sorted.bam \
    /labgenomaarea2/valentina.pavelecini/EHI/bowtie2/mapping/RF-4-B.sorted.bam \
    /labgenomaarea2/valentina.pavelecini/EHI/bowtie2/mapping/RF-5-B.sorted.bam \
    > /labgenomaarea2/valentina.pavelecini/EHI/concoct/concoct_depth.txt
```

Deu erro porque não vamos utilizar apenas os arquivos .bam, e sim os .bai, que serão índices que o CONCOCT precisa acessar. Por isso, vamos criá-los com o samtools:
```
samtools index /labgenomaarea2/valentina.pavelecini/EHI/bowtie2/mapping/PM-1-A.sorted.bam
samtools index /labgenomaarea2/valentina.pavelecini/EHI/bowtie2/mapping/PM-5-A.sorted.bam
samtools index /labgenomaarea2/valentina.pavelecini/EHI/bowtie2/mapping/RF-1-B.sorted.bam
samtools index /labgenomaarea2/valentina.pavelecini/EHI/bowtie2/mapping/RF-2-B.sorted.bam
samtools index /labgenomaarea2/valentina.pavelecini/EHI/bowtie2/mapping/RF-4-B.sorted.bam
samtools index /labgenomaarea2/valentina.pavelecini/EHI/bowtie2/mapping/RF-5-B.sorted.bam
```

Sucesso ao executar ```s -lh /labgenomaarea2/valentina.pavelecini/EHI/bowtie2/mapping/*.bai```:
```
-rw-r--r-- 1 valentina.pavelecini labgenoma 3.5M Oct 16 11:26 /labgenomaarea2/valentina.pavelecini/EHI/bowtie2/mapping/PM-1-A.sorted.bam.bai
-rw-r--r-- 1 valentina.pavelecini labgenoma 3.0M Oct 16 11:26 /labgenomaarea2/valentina.pavelecini/EHI/bowtie2/mapping/PM-5-A.sorted.bam.bai
-rw-r--r-- 1 valentina.pavelecini labgenoma 4.9M Oct 16 11:26 /labgenomaarea2/valentina.pavelecini/EHI/bowtie2/mapping/RF-1-B.sorted.bam.bai
-rw-r--r-- 1 valentina.pavelecini labgenoma 4.9M Oct 16 11:27 /labgenomaarea2/valentina.pavelecini/EHI/bowtie2/mapping/RF-2-B.sorted.bam.bai
-rw-r--r-- 1 valentina.pavelecini labgenoma 4.7M Oct 16 11:27 /labgenomaarea2/valentina.pavelecini/EHI/bowtie2/mapping/RF-4-B.sorted.bam.bai
-rw-r--r-- 1 valentina.pavelecini labgenoma 4.8M Oct 16 11:28 /labgenomaarea2/valentina.pavelecini/EHI/bowtie2/mapping/RF-5-B.sorted.bam.bai
```

Agora vamos repetir o comando original e rezar.
Atualização: Sucesso, criou o arquivo ```concoct_depth.txt```


_____________________________________________________


Etapa #3 - Executar o CONCOCT

```
concoct \
    -l 1500 \
    -t 24 \
    --coverage_file /labgenomaarea2/valentina.pavelecini/EHI/concoct/concoct_depth.txt \
    --composition_file /labgenomaarea2/valentina.pavelecini/EHI/concoct/assembly_10K.fa \
    -b /labgenomaarea2/valentina.pavelecini/EHI/concoct/concoct_out
```

Erro:
```
(/labgenomaarea2/valentina.pavelecini/conda_envs/EHI) valentina.pavelecini@pantanal04:/labgenomaarea2/valentina.pavelecini/EHI/concoct$ concoct \
>     -l 1500 \
>     -t 24 \
>     --coverage_file /labgenomaarea2/valentina.pavelecini/EHI/concoct/concoct_depth.txt \
>     --composition_file /labgenomaarea2/valentina.pavelecini/EHI/concoct/assembly_10K.fa \
>     -b /labgenomaarea2/valentina.pavelecini/EHI/concoct/concoct_out
Traceback (most recent call last):
  File "/labgenomaarea2/valentina.pavelecini/conda_envs/EHI/bin/concoct", line 10, in <module>
    from concoct.output import Output
  File "/labgenomaarea2/valentina.pavelecini/conda_envs/EHI/lib/python3.12/site-packages/concoct/__init__.py", line 1, in <module>
    import pkg_resources  # part of setuptools
    ^^^^^^^^^^^^^^^^^^^^
ModuleNotFoundError: No module named 'pkg_resources'
```

O CONCOCT está tentando importar ```pkg_resources```, um componente fornecido pelo setuptools, que não está instalado. Logo, instalamos com ```python -m pip install "setuptools<82"```, em que <82 indica que deverá ser uma versão abaixo de 82, já que acima não possuem o ```pkg_resources```:
```
Collecting setuptools<82
  Downloading setuptools-81.0.0-py3-none-any.whl.metadata (6.6 kB)
Downloading setuptools-81.0.0-py3-none-any.whl (1.1 MB)
   ━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━ 1.1/1.1 MB 3.2 MB/s  0:00:00
Installing collected packages: setuptools
  Attempting uninstall: setuptools
    Found existing installation: setuptools 84.0.0
    Uninstalling setuptools-84.0.0:
      Successfully uninstalled setuptools-84.0.0
Successfully installed setuptools-81.0.0
```


Deu errado de novo. Vou criar um env novo só pro CONCOCT com ```conda create -p /labgenomaarea2/valentina.pavelecini/conda_envs/CONCOCT python=3.10 concoct=1.1.0 scikit-learn=1.1.2 pandas=1.4.4 numpy=1.23.2 -c conda-forge -c bioconda```. Também reinstalaremos o setuptools ```python -m pip install "setuptools<82"``` e vamos rodar de novo o CONCOCT.

Atualização: no início deu certo mas depois foi terminado por limite de tempo.

```
(base) valentina.pavelecini@pantanal04:/labgenomaarea2/valentina.pavelecini/EHI/concoct/concoct_out$ sacct -j 6824 --format=JobID,JobName,State,ExitCode,Elapsed,Timelimit,MaxRSS
       JobID    JobName      State ExitCode    Elapsed  Timelimit     MaxRSS
------------ ---------- ---------- -------- ---------- ---------- ----------
6824               bash    TIMEOUT      0:0   06:00:14   06:00:00    680732K
```

Só rodar de novo e esperar eu acho.

## 19/10/2026

Deu certo!!
```
2026-10-16 16:44:20,017:INFO:root:Successfully loaded composition data.
2026-10-16 16:44:20,158:INFO:root:Successfully loaded coverage data.
2026-10-16 16:44:23,561:INFO:root:Performed PCA, resulted in 38 dimensions
2026-10-16 16:44:39,650:INFO:root:Wrote original filtered data file.
2026-10-16 16:44:44,177:INFO:root:Wrote PCA transformed file.
2026-10-16 16:44:44,189:INFO:root:Wrote PCA components file.
2026-10-16 16:44:44,189:INFO:root:PCA transformed data.
2026-10-16 16:44:44,190:INFO:root:Will call vbgmm with parameters: /labgenomaarea2/valentina.pavelecini/EHI/concoct/concoct_out/, 400, 1500, 24, 500
2026-10-16 20:05:13,082:INFO:root:Wrote assign file.
2026-10-16 20:05:13,082:INFO:root:CONCOCT Finished
2026-10-16 20:05:13,087:INFO:root:CONCOCT Finished, the log shows how it went.
```

Agora só falta a última parte do CONCOCT e poderemos seguir para Bin Refinement:
```
merge_cutup_clustering.py {params.outdir}/clustering_gt1500.csv > {params.outdir}/clustering_gt1500_merged.csv
mkdir -p {params.outdir}/concoct_bins
python {config[codedir]}/scripts/metawrap_split_concoct_bins.py {params.outdir}/clustering_gt1500_merged.csv {input.contigs} {params.outdir}/concoct_bins
```

1 Parte: 
```
merge_cutup_clustering.py \
  /labgenomaarea2/valentina.pavelecini/EHI/concoct/concoct_out/clustering_gt1500.csv \
  > /labgenomaarea2/valentina.pavelecini/EHI/concoct/concoct_out/clustering_gt1500_merged.csv
```
Output:
```
No consensus cluster for contig k141_28703: [('142', 2), ('74', 3)]      Chosen cluster: 74
No consensus cluster for contig k141_541355: [('7', 8), ('71', 1), ('143', 1)]   Chosen cluster: 7
No consensus cluster for contig k141_428952: [('74', 1), ('92', 1), ('115', 1)]  Chosen cluster: 74
No consensus cluster for contig k141_115652: [('137', 1), ('149', 4), ('146', 1)]        Chosen cluster: 149
No consensus cluster for contig k141_30009: [('74', 1), ('110', 4)]      Chosen cluster: 110
No consensus cluster for contig k141_571434: [('141', 1), ('85', 5)]     Chosen cluster: 85
No consensus cluster for contig k141_202434: [('5', 24), ('13', 1)]      Chosen cluster: 5
No consensus cluster for contig k141_344901: [('74', 1), ('115', 1)]     Chosen cluster: 74
No consensus cluster for contig k141_31580: [('71', 1), ('185', 1)]      Chosen cluster: 71
No consensus cluster for contig k141_317255: [('13', 1), ('185', 8)]     Chosen cluster: 185
No consensus cluster for contig k141_260400: [('60', 6), ('110', 4)]     Chosen cluster: 60
No consensus cluster for contig k141_261048: [('143', 2), ('62', 1)]     Chosen cluster: 143
No consensus cluster for contig k141_89941: [('14', 1), ('74', 2)]       Chosen cluster: 74
No consensus cluster for contig k141_289144: [('13', 2), ('39', 26)]     Chosen cluster: 39
No consensus cluster for contig k141_631716: [('68', 6), ('38', 1)]      Chosen cluster: 68
No consensus cluster for contig k141_432476: [('68', 4), ('92', 1)]      Chosen cluster: 68
No consensus cluster for contig k141_204143: [('38', 1), ('74', 1)]      Chosen cluster: 38
No consensus cluster for contig k141_574867: [('39', 8), ('13', 1)]      Chosen cluster: 39
No consensus cluster for contig k141_290038: [('91', 1), ('36', 1)]      Chosen cluster: 91
No consensus cluster for contig k141_604644: [('142', 2), ('74', 2)]     Chosen cluster: 142
No consensus cluster for contig k141_319516: [('74', 1), ('85', 1)]      Chosen cluster: 74
No consensus cluster for contig k141_290743: [('113', 2), ('17', 1)]     Chosen cluster: 113
No consensus cluster for contig k141_91887: [('38', 1), ('60', 1)]       Chosen cluster: 38
No consensus cluster for contig k141_234288: [('87', 15), ('156', 1)]    Chosen cluster: 87
No consensus cluster for contig k141_405314: [('5', 11), ('13', 1)]      Chosen cluster: 5
No consensus cluster for contig k141_63469: [('74', 7), ('168', 1)]      Chosen cluster: 74
No consensus cluster for contig k141_520318: [('87', 6), ('143', 1)]     Chosen cluster: 87
No consensus cluster for contig k141_548358: [('110', 1), ('74', 1)]     Chosen cluster: 110
No consensus cluster for contig k141_63818: [('185', 11), ('13', 1)]     Chosen cluster: 185
No consensus cluster for contig k141_406296: [('85', 1), ('139', 3)]     Chosen cluster: 139
No consensus cluster for contig k141_35888: [('153', 1), ('40', 1)]      Chosen cluster: 153
No consensus cluster for contig k141_36013: [('142', 2), ('74', 1)]      Chosen cluster: 142
No consensus cluster for contig k141_349264: [('117', 6), ('74', 1)]     Chosen cluster: 117
No consensus cluster for contig k141_8551: [('49', 7), ('116', 2)]       Chosen cluster: 49
No consensus cluster for contig k141_322226: [('110', 3), ('183', 1)]    Chosen cluster: 110
No consensus cluster for contig k141_236784: [('74', 1), ('15', 2)]      Chosen cluster: 15
No consensus cluster for contig k141_151433: [('5', 4), ('39', 2)]       Chosen cluster: 5
No consensus cluster for contig k141_37252: [('54', 12), ('11', 2)]      Chosen cluster: 54
No consensus cluster for contig k141_494186: [('87', 1), ('143', 1)]     Chosen cluster: 87
No consensus cluster for contig k141_350687: [('113', 1), ('74', 1)]     Chosen cluster: 113
No consensus cluster for contig k141_237746: [('181', 1), ('74', 1)]     Chosen cluster: 181
No consensus cluster for contig k141_437323: [('110', 2), ('146', 1)]    Chosen cluster: 110
No consensus cluster for contig k141_181057: [('82', 1), ('143', 1)]     Chosen cluster: 82
No consensus cluster for contig k141_123710: [('113', 1), ('115', 1), ('74', 2), ('142', 2)]     Chosen cluster: 74
No consensus cluster for contig k141_637610: [('68', 1), ('60', 1)]      Chosen cluster: 68
No consensus cluster for contig k141_466480: [('14', 1), ('68', 7)]      Chosen cluster: 68
No consensus cluster for contig k141_238944: [('113', 2), ('49', 1)]     Chosen cluster: 113
No consensus cluster for contig k141_580385: [('110', 1), ('181', 6)]    Chosen cluster: 181
No consensus cluster for contig k141_239549: [('74', 1), ('115', 1)]     Chosen cluster: 74
No consensus cluster for contig k141_210017: [('110', 15), ('49', 1)]    Chosen cluster: 110
No consensus cluster for contig k141_552691: [('5', 21), ('39', 1)]      Chosen cluster: 5
No consensus cluster for contig k141_638902: [('39', 3), ('13', 3)]      Chosen cluster: 39
No consensus cluster for contig k141_353070: [('13', 1), ('39', 11)]     Chosen cluster: 39
No consensus cluster for contig k141_667983: [('181', 3), ('110', 2)]    Chosen cluster: 181
No consensus cluster for contig k141_468643: [('81', 1), ('156', 1)]     Chosen cluster: 81
No consensus cluster for contig k141_497173: [('181', 1), ('110', 1)]    Chosen cluster: 181
No consensus cluster for contig k141_270283: [('40', 1), ('11', 6)]      Chosen cluster: 11
No consensus cluster for contig k141_497337: [('98', 1), ('110', 1)]     Chosen cluster: 98
No consensus cluster for contig k141_354370: [('122', 1), ('74', 1)]     Chosen cluster: 122
No consensus cluster for contig k141_211515: [('39', 22), ('13', 2)]     Chosen cluster: 39
No consensus cluster for contig k141_298407: [('7', 4), ('71', 1)]       Chosen cluster: 7
No consensus cluster for contig k141_640693: [('5', 28), ('13', 1)]      Chosen cluster: 5
No consensus cluster for contig k141_440674: [('92', 2), ('142', 1)]     Chosen cluster: 92
No consensus cluster for contig k141_555171: [('54', 2), ('11', 1)]      Chosen cluster: 54
No consensus cluster for contig k141_212604: [('146', 1), ('74', 3)]     Chosen cluster: 74
No consensus cluster for contig k141_555497: [('87', 14), ('156', 1)]    Chosen cluster: 87
No consensus cluster for contig k141_527610: [('17', 1), ('156', 3)]     Chosen cluster: 156
No consensus cluster for contig k141_613904: [('142', 3), ('92', 1)]     Chosen cluster: 142
No consensus cluster for contig k141_71643: [('162', 3), ('92', 1)]      Chosen cluster: 162
No consensus cluster for contig k141_329776: [('81', 2), ('143', 1)]     Chosen cluster: 81
No consensus cluster for contig k141_188457: [('85', 1), ('49', 1)]      Chosen cluster: 85
No consensus cluster for contig k141_672806: [('15', 1), ('74', 1)]      Chosen cluster: 15
No consensus cluster for contig k141_245376: [('40', 1), ('11', 10)]     Chosen cluster: 11
No consensus cluster for contig k141_386346: [('11', 1), ('35', 1)]      Chosen cluster: 11
No consensus cluster for contig k141_587582: [('120', 1), ('7', 2)]      Chosen cluster: 7
No consensus cluster for contig k141_302812: [('115', 1), ('9', 1)]      Chosen cluster: 115
No consensus cluster for contig k141_559143: [('140', 2), ('57', 1)]     Chosen cluster: 140
No consensus cluster for contig k141_386952: [('142', 2), ('92', 1)]     Chosen cluster: 142
No consensus cluster for contig k141_104509: [('132', 2), ('74', 1)]     Chosen cluster: 132
No consensus cluster for contig k141_75001: [('40', 1), ('11', 3)]       Chosen cluster: 11
No consensus cluster for contig k141_303806: [('74', 5), ('142', 1)]     Chosen cluster: 74
No consensus cluster for contig k141_20119: [('87', 1), ('143', 1)]      Chosen cluster: 87
No consensus cluster for contig k141_192188: [('74', 1), ('49', 1)]      Chosen cluster: 74
No consensus cluster for contig k141_447201: [('156', 1), ('7', 1)]      Chosen cluster: 156
No consensus cluster for contig k141_305906: [('74', 3), ('181', 1)]     Chosen cluster: 74
No consensus cluster for contig k141_678259: [('40', 1), ('54', 1)]      Chosen cluster: 40
No consensus cluster for contig k141_591721: [('82', 2), ('142', 1)]     Chosen cluster: 82
No consensus cluster for contig k141_679229: [('87', 7), ('143', 1)]     Chosen cluster: 87
No consensus cluster for contig k141_251975: [('92', 3), ('142', 1)]     Chosen cluster: 92
No consensus cluster for contig k141_52188: [('13', 1), ('185', 2)]      Chosen cluster: 185
No consensus cluster for contig k141_167518: [('98', 1), ('11', 1)]      Chosen cluster: 98
No consensus cluster for contig k141_593857: [('68', 7), ('60', 1)]      Chosen cluster: 68
No consensus cluster for contig k141_167575: [('5', 38), ('13', 1)]      Chosen cluster: 5
No consensus cluster for contig k141_25393: [('92', 2), ('142', 1)]      Chosen cluster: 92
No consensus cluster for contig k141_366288: [('105', 5), ('85', 1)]     Chosen cluster: 105
No consensus cluster for contig k141_681305: [('49', 17), ('74', 1)]     Chosen cluster: 49
No consensus cluster for contig k141_54087: [('156', 1), ('49', 8)]      Chosen cluster: 49
No consensus cluster for contig k141_681320: [('57', 1), ('153', 2)]     Chosen cluster: 153
No consensus cluster for contig k141_681337: [('113', 3), ('74', 1)]     Chosen cluster: 113
No consensus cluster for contig k141_451863: [('110', 3), ('184', 1)]    Chosen cluster: 110
No consensus cluster for contig k141_226257: [('142', 1), ('92', 4)]     Chosen cluster: 92
```

2 parte:
```
mkdir -p concoct/concoct_bins
```

3 parte: Tem um problema em que ```metawrap_split_concoct_bins.py``` faz parte da pipeline do Metawrap, mas não utilizei esse software até agora.
```
python /labgenomaarea2/valentina.pavelecini/EHI/concoct/metawrap_split_concoct_bins.py \
    concoct/concoct_out/clustering_gt1500_merged.csv \
    Megahit/coassembly/final.contigs.fa \
    concoct/concoct_bins
```
Não sei como prosseguir :=

## 21/10/2026

Entrando em contato com o pessoal do EHI, recebi a seguinte resposta:

```
Dear Valentina

The first chunk you mention is simply a bridge code to generate some extra analysis that requires a different pipeline, so it’s safe to ignore it in your case.

The second chunk is to turn concoct output usable with the metawrap module, which is used for refining bins.

A few things: the pipeline is quite old and we don’t use it anymore at the EHI. We don’t rely on CONCOCT anymore by use Semibin2 and Comebin2, since they perform significantly better. In addition, there are other bin refiners like binette or magscore you might want to use instead of metawrap.

Hope this helps,
Best,
Antton
```

Vamos primeiro fazer uma avaliação da qualidade dos bins produzidos pelo Metabat, Maxbin e CONCOCT com CheckM2. Se ela for insuficiente, vamos utilizar Semibin2 e Comebin2, e para refinamento, Binette ou Magscore.
Ou seja, relembrando o que fizemos e o que falta:
```
FEITO //////////////    METABAT
FEITO //////////////    # summarise contig depths
FEITO /////////////     # Run metabat2

CONCOCT
FEITO /////////////     #1 - Fragmentar a coassembly
FEITO /////////////     #2 - Calcular a cobertura dos fragmentos
#3 - Executar o CONCOCT ---> CheckM2 ---> Qualidade insuficiente ---> Semibin2 + Comebin2
#4 - Reunir os fragmentos e reconstruir os bins ---> Binette

BIN REFINEMENT
# setup checkm2 db path (in case of first run)
# Rename output files, and sort metawrap by bin name
# Rename metawrap bins to match coassembly group:
# Compress output bins
# Print the number of MAGs to a file for combining with the assembly report
# Reformat MAG headers for CoverM

TAXONOMIC ANNOTATION
# Run GTDB-tk

FUNCTIONAL ANNOTATION
# DRAM.py annotate
# DRAM.py distill

MAG DEREPLICATION

MAPPING TO MAG CATALOGUE
# Concatenate MAGs
# Index the coassembly
# Bowtie2
# Relative abundance
# MAG coverage
```

Pra rodar o filtro de qualidade vamos usar o CheckM2. Vou voltar para o env EHI e instalar com ```conda install-c bioconda checkm2```. Não deu certo por alguma razão então incluí os dois canais especificamente ```conda install -c conda-forge -c bioconda checkm2 -y```... e não funcionou também? Teste c libmamba n rolou tb ```conda install --solver=libmamba -c conda-forge -c bioconda checkm2 -y```. PARA SEXTA: CRIAR UM ENV SEPARADO!!!

## 23/10/2026

Consegui criando um env novo eba!! Agora pro uso em si:

```checkm2 predict --threads 24 --input <folder_with_bins> --output-directory <output_folder> ```

Vou começar entrando na sessão do tmux com ```tmux new -s checkm2``` e fazendo o primeiro comando, do MAXBIN. Devo observar também que a etapa do Concoct não gerou bins, apenas um cluster. Criamos uma pasta só pros outputs desta etapa do CheckM2 com ```mkdir checkm2``` e iniciamos o comando:

```checkm2 predict --threads 24 --input /labgenomaarea2/valentina.pavelecini/EHI/maxbin/maxbin2_bins --output-directory /labgenomaarea2/valentina.pavelecini/EHI/checkm2 ```

Teve um pequeno erro em que ele não reconheceu as extensões .fa dos bins, por isso adicionamos ```-x fa``` no final do comando para indicar a extensão correta, como o próprio programa indicou na mensagem de erro. Vamos também separar em linhas pra deixar o comando mais claro e criar um diretório apenas para os resultados do Maxbin:

```
checkm2 predict \
  --threads 24 \
  --input /labgenomaarea2/valentina.pavelecini/EHI/maxbin/maxbin2_bins \
  --output-directory /labgenomaarea2/valentina.pavelecini/EHI/checkm2/maxbin \
  -x fa
```

E mais um erro, não temos a database DIAMOND, a própria mensagem de erro indica o comando de download com ```checkm2 database --download``` então rodamos este. Tive que rodar fora do tmux porque dentro não estava funcionando (?). Deu mais um erro por falta de memória então adicionamos MAIS UMA LINHA indicando pra rodar o comando com baixa memória:
```
checkm2 predict \
  --threads 8 \
  --lowmem \
  --resume \
  --input /labgenomaarea2/valentina.pavelecini/EHI/maxbin/maxbin2_bins \
  --output-directory /labgenomaarea2/valentina.pavelecini/EHI/checkm2/maxbin \
  -x fa
```
Mais um erro puta que o pariu agr é problema no database DIAMOND. Nem sei como resolver esta merda.

## 26/10/2026

Cara sei lá honestamente acho que é melhor trocar pro BUSCO + GUNC


## 28/10/2026

Lembrando nossa run:
```
FEITO //////////////    METABAT
FEITO //////////////    # summarise contig depths
FEITO /////////////     # Run metabat2

CONCOCT
FEITO /////////////     #1 - Fragmentar a coassembly
FEITO /////////////     #2 - Calcular a cobertura dos fragmentos
#3 - Executar o CONCOCT ---> BUSCO e GUNC ---> Qualidade insuficiente ---> Semibin2 + Comebin2
#4 - Reunir os fragmentos e reconstruir os bins ---> Pular?

BIN REFINEMENT ---> Binette
# setup checkm2 db path (in case of first run)
# Rename output files, and sort metawrap by bin name
# Rename metawrap bins to match coassembly group:
# Compress output bins
# Print the number of MAGs to a file for combining with the assembly report
# Reformat MAG headers for CoverM

TAXONOMIC ANNOTATION
# Run GTDB-tk

FUNCTIONAL ANNOTATION
# DRAM.py annotate
# DRAM.py distill

MAG DEREPLICATION

MAPPING TO MAG CATALOGUE
# Concatenate MAGs
# Index the coassembly
# Bowtie2
# Relative abundance
# MAG coverage
```

Vamos substituir o CONCOCT pelo Semibin2. Começamos criando um env com o software com:
```
conda create -p /labgenomaarea2/valentina.pavelecini/conda_envs/semibin2 \
  -c conda-forge -c bioconda semibin -y
```
Depois, vamos abrir uma janela no tmux com ```tmux new -s semibin2``` e rodar:
```
set -o pipefail

SemiBin2 single_easy_bin \
  --self-supervised \
  -i /labgenomaarea2/valentina.pavelecini/EHI/Megahit/coassembly/final.contigs.fa \
  -b \
  /labgenomaarea2/valentina.pavelecini/EHI/bowtie2/mapping/PM-1-A.sorted.bam \
  /labgenomaarea2/valentina.pavelecini/EHI/bowtie2/mapping/PM-5-A.sorted.bam \
  /labgenomaarea2/valentina.pavelecini/EHI/bowtie2/mapping/RF-1-B.sorted.bam \
  /labgenomaarea2/valentina.pavelecini/EHI/bowtie2/mapping/RF-2-B.sorted.bam \
  /labgenomaarea2/valentina.pavelecini/EHI/bowtie2/mapping/RF-4-B.sorted.bam \
  /labgenomaarea2/valentina.pavelecini/EHI/bowtie2/mapping/RF-5-B.sorted.bam \
  -o /labgenomaarea2/valentina.pavelecini/EHI/semibin2/coassembly \
  -t 8 \
  2>&1 | tee /labgenomaarea2/valentina.pavelecini/EHI/semibin2/semibin2.log
```

Está rodando na janela do Tmux! Agora só esperar.

## 30/10/2026

Relembrando as próximas etapas:
```
# Semibin2 
# BUSCO e GUNC

BIN REFINEMENT ---> Binette
# setup checkm2 db path (in case of first run)
# Rename output files, and sort metawrap by bin name
# Rename metawrap bins to match coassembly group:
# Compress output bins
# Print the number of MAGs to a file for combining with the assembly report
# Reformat MAG headers for CoverM

TAXONOMIC ANNOTATION
# Run GTDB-tk

FUNCTIONAL ANNOTATION
# DRAM.py annotate
# DRAM.py distill

MAG DEREPLICATION

MAPPING TO MAG CATALOGUE
# Concatenate MAGs
# Index the coassembly
# Bowtie2
# Relative abundance
# MAG coverage
```


Output do Semibin2:
```
2026-10-28 11:53:54 pantanal SemiBin2[3084646] INFO Running SemiBin2 version 2.6.0
2026-10-28 11:53:54 pantanal SemiBin2[3084646] INFO Binning for short_read
2026-10-28 11:54:15 pantanal SemiBin2[3084646] WARNING Did not detect GPU or CUDA was not installed/supported, using CPU.
2026-10-28 11:54:19 pantanal SemiBin2[3084646] INFO Generating training data...
2026-10-28 11:58:03 pantanal SemiBin2[3084646] INFO Calculating coverage for every sample.
2026-10-28 11:59:27 pantanal SemiBin2[3084646] INFO Processed: /labgenomaarea2/valentina.pavelecini/EHI/bowtie2/mapping/PM-1-A.sorted.bam
2026-10-28 12:00:09 pantanal SemiBin2[3084646] INFO Processed: /labgenomaarea2/valentina.pavelecini/EHI/bowtie2/mapping/PM-5-A.sorted.bam
2026-10-28 12:05:11 pantanal SemiBin2[3084646] INFO Processed: /labgenomaarea2/valentina.pavelecini/EHI/bowtie2/mapping/RF-1-B.sorted.bam
2026-10-28 12:08:11 pantanal SemiBin2[3084646] INFO Processed: /labgenomaarea2/valentina.pavelecini/EHI/bowtie2/mapping/RF-2-B.sorted.bam
2026-10-28 12:08:11 pantanal SemiBin2[3084646] INFO Processed: /labgenomaarea2/valentina.pavelecini/EHI/bowtie2/mapping/RF-4-B.sorted.bam
2026-10-28 12:11:42 pantanal SemiBin2[3084646] INFO Processed: /labgenomaarea2/valentina.pavelecini/EHI/bowtie2/mapping/RF-5-B.sorted.bam
2026-10-28 12:12:26 pantanal SemiBin2[3084646] INFO Start training from a single sample.
2026-10-28 12:12:27 pantanal SemiBin2[3084646] INFO Training model...
  0%|          | 0/15 [00:00<?, ?it/s]/labgenomaarea2/valentina.pavelecini/conda_envs/semibin2/lib/python3.14/multiprocessing/resource_tracker.py:475: UserWarning: resource_tracker: There appear to be 1 leaked semaphore objects to clean up at shutdown: {'/mp-ti_ah8e_'}
  warnings.warn(
Killed
```

SemiBinRun.log:
```
[2026-10-28 11:53:54,747] INFO: Running SemiBin2 version 2.6.0
[2026-10-28 11:53:54,748] DEBUG: Starting SemiBin2 with arguments: ['single_easy_bin', '--self-supervised', '-i', '/labgenomaarea2/valentina.pavele>
[2026-10-28 11:53:54,748] DEBUG: Parsed arguments as: Namespace(verbose=False, quiet=False, cmd='single_easy_bin', contig_fasta='/labgenomaarea2/va>
[2026-10-28 11:53:54,749] INFO: Binning for short_read
[2026-10-28 11:54:15,984] WARNING: Did not detect GPU or CUDA was not installed/supported, using CPU.
[2026-10-28 11:54:19,194] INFO: Generating training data...
[2026-10-28 11:54:25,982] DEBUG: Start generating kmer features from fasta file.
[2026-10-28 11:58:03,637] INFO: Calculating coverage for every sample.
[2026-10-28 11:59:27,048] INFO: Processed: /labgenomaarea2/valentina.pavelecini/EHI/bowtie2/mapping/PM-1-A.sorted.bam
[2026-10-28 12:00:09,272] INFO: Processed: /labgenomaarea2/valentina.pavelecini/EHI/bowtie2/mapping/PM-5-A.sorted.bam
[2026-10-28 12:05:11,633] INFO: Processed: /labgenomaarea2/valentina.pavelecini/EHI/bowtie2/mapping/RF-1-B.sorted.bam
[2026-10-28 12:08:11,693] INFO: Processed: /labgenomaarea2/valentina.pavelecini/EHI/bowtie2/mapping/RF-2-B.sorted.bam
[2026-10-28 12:08:11,698] INFO: Processed: /labgenomaarea2/valentina.pavelecini/EHI/bowtie2/mapping/RF-4-B.sorted.bam
[2026-10-28 12:11:42,208] INFO: Processed: /labgenomaarea2/valentina.pavelecini/EHI/bowtie2/mapping/RF-5-B.sorted.bam
[2026-10-28 12:12:26,319] INFO: Start training from a single sample.
[2026-10-28 12:12:27,738] INFO: Training model...
[2026-10-28 12:12:27,739] DEBUG: Reading training data for index 0...
[2026-10-28 12:12:29,303] DEBUG: Data shape from file `/labgenomaarea2/valentina.pavelecini/EHI/semibin2/coassembly/data.csv`: (23645, 142)
[2026-10-28 12:12:29,303] DEBUG: Data shape from file `/labgenomaarea2/valentina.pavelecini/EHI/semibin2/coassembly/data_split.csv` (split data fil>
[2026-10-28 12:12:29,435] DEBUG: Number of must-link pairs: 11172
[2026-10-28 12:12:29,435] DEBUG: Number of cannot-link pairs: 4000000
```

O comando até chegou a produzir os dados a partir dos contigs, o cálculo de cobertura dos seis BAMs, e a preparação para os dados de treinamento, mas falhou na hora de treinar o modelo. Como só faltou essa parte, vamos criar uma pasta separada só pra essa parte com ```mkdir -p /labgenomaarea2/valentina.pavelecini/EHI/semibin2/training``` e vamos usar um subcomando (```tran_self```) para rodar apenas as partes que faltaram:
```
set -o pipefail

SemiBin2 train_self \
  --data /labgenomaarea2/valentina.pavelecini/EHI/semibin2/coassembly/data.csv \
  --data-split /labgenomaarea2/valentina.pavelecini/EHI/semibin2/coassembly/data_split.csv \
  -o /labgenomaarea2/valentina.pavelecini/EHI/semibin2/training \
  --batch-size 128 \
  --epochs 15 \
  -p 1 \
  --engine cpu \
  2>&1 | tee /labgenomaarea2/valentina.pavelecini/EHI/semibin2/training/train.log
```
Em que:
- ```set -o pipefail``` = faz o terminal identificar erros no comando.
- ```SemiBin2 train_self``` = Inicia o treinamento do modelo com aprendizagem autossupervisionada.
- ```--data data.csv``` = Informa os dados de características das sequências já gerados.
- ```--data-split data_split.csv``` = Informa os dados de sequências usados no treinamento.
- ```-o .../training``` = Diretório de saída dos dados do treinamento.
- ```--batch-size 128``` = Define 128 registros por lote de treinamento. É menor que o padrão 2048 e busca reduzir o uso de memória.
- ```--epochs 15``` = 15 ciclos de treinamento.
- ```-p 1``` = Usa 1 processo.
- ```--engine cpu``` Executa o treinamento na CPU.
- ```2>&1``` = Redireciona as mensagens de erro para a mesma saída das mensagens normais.
- ```tee train.log``` = Exibe o andamento no terminal e grava o registro em train.log.

Deu erro então vamos pedir recursos na janela do tmux ```srun --partition=LAD_geral --nodes=1 --ntasks=1 --cpus-per-task=2 --mem=16G --time=6:00:00 --pty bash``` e enviamos.

## 04/11/2026

Sucesso!!! O SemiBin2 treinou o modelo.

```
>   --epochs 15 \
>   -p 1 \
>   --engine cpu \
>   2>&1 | tee /labgenomaarea2/valentina.pavelecini/EHI/semibin2/training/train.log
2026-10-30 10:37:42 pantanal05 SemiBin2[415182] INFO Running SemiBin2 version 2.6.0
2026-10-30 10:37:46 pantanal05 SemiBin2[415182] INFO Running with CPU.
2026-10-30 10:37:48 pantanal05 SemiBin2[415182] INFO Start training from a single sample.
2026-10-30 10:37:48 pantanal05 SemiBin2[415182] INFO Training model...
100%|██████████| 15/15 [2:15:15<00:00, 541.05s/it]                                                                                                  
2026-10-30 12:53:08 pantanal05 SemiBin2[415182] INFO Training finished.
If you find SemiBin useful, please cite:
        Pan, S.; Zhu, C.; Zhao, XM.; Coelho, LP. A deep siamese neural network improves metagenome-assembled genomes in microbiome datasets across different environments. Nat Commun 13, 2326 (2022). https://doi.org/10.1038/s41467-022-29843-y

        Pan, S.; Zhao, XM; Coelho, LP. SemiBin2: self-supervised contrastive learning leads to better MAGs for short- and long-read sequencing. Bioinformatics Volume 39, Issue Supplement_1, June 2023, Pages i21–i29. https://doi.org/10.1093/bioinformatics/btad209
```

Criamos um diretório com ```mkdir -p /labgenomaarea2/valentina.pavelecini/EHI/semibin2/bins```. Na documentação oficial, o próximo comando é o seguinte:

```
SemiBin bin \
    -i S1.fa \
    --model S1_output/model.h5 \
    --data S1_output/data.csv \
    -o S1_output

```

Então adaptamos e rodamos o comando abaixo:

```
set -o pipefail

SemiBin2 bin \
  -i /labgenomaarea2/valentina.pavelecini/EHI/Megahit/coassembly/final.contigs.fa \
  -o /labgenomaarea2/valentina.pavelecini/EHI/semibin2/bins \
  --data /labgenomaarea2/valentina.pavelecini/EHI/semibin2/coassembly/data.csv \
  --model /labgenomaarea2/valentina.pavelecini/EHI/semibin2/training/model.pt \
  -p 4 \
  --engine cpu \
  2>&1 | tee /labgenomaarea2/valentina.pavelecini/EHI/semibin2/bins/binning.log
```
Em que:
- ```SemiBin2 bin``` = executa o agrupamento dos contigs em bins.
- ```-i``` = arquivo FASTA da coassembly.
-```o:``` = diretório onde serão salvos os resultados.
- ```--data``` = arquivo de características gerado na primeira etapa.
- ```--model```= modelo treinado na segunda etapa.
- ```-p``` número de processos.
- ```--engine cpu``` = utiliza a CPU.


E esperamos:

```
2026-11-04 22:09:07 pantanal SemiBin2[389536] INFO Running with CPU.
2026-11-04 22:09:11 pantanal SemiBin2[389536] INFO Start binning.
2026-11-04 22:10:53 pantanal SemiBin2[389536] INFO Number of bins prior to reclustering: 129
2026-11-04 22:10:55 pantanal SemiBin2[389536] INFO Running naive ORF finder
2026-11-04 22:25:21 pantanal SemiBin2[389536] INFO Number of bins after reclustering: 145
2026-11-04 22:25:21 pantanal SemiBin2[389536] INFO Binning summary:
2026-11-04 22:25:21 pantanal SemiBin2[389536] INFO   Bins produced: 145
2026-11-04 22:25:21 pantanal SemiBin2[389536] INFO   Contigs binned: 21,999 / 63,170 (34.8%)
2026-11-04 22:25:21 pantanal SemiBin2[389536] INFO   Basepairs binned: 175,033,155 / 256,725,534 (68.2%)
2026-11-04 22:25:21 pantanal SemiBin2[389536] INFO   Unbinned: 1,646 contigs (7,803,259 bp) passed the length filter but were not binned; 39,525 contigs (73,889,120 bp) too short (< 2,500 bp)
2026-11-04 22:25:21 pantanal SemiBin2[389536] INFO   Bin size (bp): mean 1,207,125, median 765,834, min 202,647, max 6,701,169
2026-11-04 22:25:21 pantanal SemiBin2[389536] INFO   Contigs per bin: mean 151.7, median 98
2026-11-04 22:25:21 pantanal SemiBin2[389536] INFO   Note: these bins are not quality-controlled and should not be treated as MAGs without further QC (e.g., checking completeness and contamination with CheckM2, and chimerism with GUNC)
2026-11-04 22:25:21 pantanal SemiBin2[389536] INFO Binning finished
If you find SemiBin useful, please cite:
        Pan, S.; Zhu, C.; Zhao, XM.; Coelho, LP. A deep siamese neural network improves metagenome-assembled genomes in microbiome datasets across different environments. Nat Commun 13, 2326 (2022). https://doi.org/10.1038/s41467-022-29843-y

        Pan, S.; Zhao, XM; Coelho, LP. SemiBin2: self-supervised contrastive learning leads to better MAGs for short- and long-read sequencing. Bioinformatics Volume 39, Issue Supplement_1, June 2023, Pages i21–i29. https://doi.org/10.1093/bioinformatics/btad209
```

Sugoi.

## 11/11/2026

Lembrete das próximas etapas:

```
CHECK DE QUALIDADE - BUSCO + GUNC ou CHECKM original
# setup checkm2 db path (in case of first run)

REFINAMENTO - BINETTE
# Rename output files, and sort metawrap by bin name
# Rename metawrap bins to match coassembly group:
# Compress output bins
# Print the number of MAGs to a file for combining with the assembly report
# Reformat MAG headers for CoverM

TAXONOMIC ANNOTATION
# Run GTDB-tk

FUNCTIONAL ANNOTATION
# DRAM.py annotate
# DRAM.py distill

MAG DEREPLICATION

MAPPING TO MAG CATALOGUE
# Concatenate MAGs
# Index the coassembly
# Bowtie2
# Relative abundance
# MAG coverage
```

Troubleshooting o CheckM2. Vamos tentar trocar ele pelo CheckM original com ```conda install bioconda::checkm-genome``` como indicado no site oficial, num diretório novo em ```/labgenomaarea2/valentina.pavelecini/EHI/checkm```

```
done
WARNING conda.conda_pypi.main:notify_externally_managed_future(156):
  Did you know? You can install many PyPI packages with conda
  using the conda-pypi beta. Get started:
    https://docs.conda.io/projects/conda/en/stable/new-features.html
```

Vamos rodar o programa com checkm lineage_wf, porque ele é o fluxo padrão do CheckM para avaliar a qualidade de genomas reconstruídos (bins/MAGs) quando não temos uma classificação taxonômica prévia confiável para escolher os marcadores:

```
checkm lineage_wf -t 8 -x fa \
    /labgenomaarea2/valentina.pavelecini/EHI/maxbin/maxbin2_bins \
    /labgenomaarea2/valentina.pavelecini/EHI/checkm/Maxbin2 \
    2>&1 | tee /labgenomaarea2/valentina.pavelecini/EHI/checkm/Maxbin2/checkm.log
```

Deu erro porque ele tenta importar uma interface antiga do setuptools, então vamos baixar essa interface antiga:
```
conda install \
  -p /labgenomaarea2/valentina.pavelecini/conda_envs/semibin2 \
  -c conda-forge \
  "setuptools=80.9.0"
```

Deu mais um erro porque não tem o banco de dados. Criamos um diretório novo em ```mkdir -p /home/valentina.pavelecini/databases/checkm_data``` e instalamos com ```wget https://data.ace.uq.edu.au/public/CheckM_databases/checkm_data_2015_01_16.tar.gz```. Depois descomprimimos com ```tar -xzf checkm_data_2015_01_16.tar.gz```. Erro de novo porque precisa de mais memória então vamos tmux ner ```srun -N 1 -n 1 -c 8 -t 2:00:00 --mem=64G --pty bash -i```

## 16/11/2026

Rodei mais uma vez o CheckM, corrigindo os problemas, e funcionou! Agora, vamos usar o Binette para substituir o Metawrap. Primeiro, vamos baixar o Binette com ```conda install -c bioconda binette``` no ambiente EHI. Ele também precisa do banco de dados do CheckM2, que vamos baixar com ```conda install -c bioconda checkm2```, ```mkdir -p /home/valentina.pavelecini/databases/checkm2```, e ```checkm2 database --download --path /home/valentina.pavelecini/databases/checkm2```. Teve problema foda-se quero usar outro bancod e dados CHEGA de checkm2. E mano tem realmente algum problema na hora de baixar os programas porque nem o binette tá baixando:
```
(/labgenomaarea2/valentina.pavelecini/conda_envs/EHI) valentina.pavelecini@pantanal:/labgenomaarea2/valentina.pavelecini$ conda install -c bioconda checkm2
Channels:
 - bioconda
 - conda-forge
Platform: linux-64
Collecting package metadata (repodata.json): done
Solving environment: - (/labgenomaarea2/valentina.pavelecini/conda_envs/EHI) valentina.pavelecini@pantanal:/labgenomaarea2/valentina.pavelecini$ checkm2 database --download \
>     --path /home/valentina.pavelecini/databases/checkm2

Command 'checkm2' not found, did you mean:

  command 'checkmk' from deb check (0.10.0-3build2)

Try: apt install <deb name>

(/labgenomaarea2/valentina.pavelecini/conda_envs/EHI) valentina.pavelecini@pantanal:/labgenomaarea2/valentina.pavelecini$ conda install -c bioconda binette
Channels:
 - bioconda
 - conda-forge
Platform: linux-64
Collecting package metadata (repodata.json): done
Solving environment: / (/labgenomaarea2/valentina.pavelecini/conda_envs/EHI) valentina.pavelecini@pantanal:/labgenomaarea2/valentina.pavelecini$ binette --help
binette: command not found
```

QUARTA FEIRA: resolver pq não tá baixando a porra dos programas.


## 18/11/2026

Então né o que acontece aparentemente é que tem um problema que o environment tá inconsistente oh my god bro. Vamos criar outro env então é os guri né ```conda create -n binette_checkm2 -c conda-forge -c bioconda python=3.10 binette=1.2.1 checkm2 -y```

```
Solving environment: | (/labgenomaarea2/valentina.pavelecini/conda_envs/EHI) valentina.pavelecini@pantanal:/labgenomaarea2/valentina.pavelecini$ conda install --dry-run --solver classic -c conda-forge -c bioconda binette=1.2.1
Collecting package metadata (current_repodata.json): done
Solving environment: -
The environment is inconsistent, please check the package plan carefully
The following packages are causing the inconsistency:

  - conda-forge/noarch::packaging==26.3=pyhc364b38_0
  - bioconda/linux-64::expressbetadiversity==1.0.10=h9948957_6
  - conda-forge/noarch::threadpoolctl==3.7.0=pyhc455866_0
  - conda-forge/linux-64::matplotlib-base==3.11.1=py312h4c94fcb_2
  - conda-forge/linux-64::fonttools==4.65.0=py312hfd18d64_0
  - conda-forge/noarch::python-gil==3.12.14=hd8ed1ab_3
  - bioconda/linux-64::idba==1.1.3=h9948957_5
  - conda-forge/noarch::jinja2==3.1.6=pyhcf101f3_1
  - conda-forge/linux-64::sqlalchemy==2.0.52=py312h5253ce2_0
  - conda-forge/linux-64::scipy==1.18.0=py312h54fa4ab_0
  - conda-forge/noarch::psycopg2-binary==2.9.12=pyhd8ed1ab_1
  - conda-forge/linux-64::biom-format==2.1.17=py312h5253ce2_1
  - conda-forge/noarch::six==1.17.0=pyhe01879c_1
  - conda-forge/noarch::pysocks==1.7.1=pyha55dd90_7
  - conda-forge/noarch::argparse-manpage-birdtools==1.7.0=pyhd8ed1ab_1
  - bioconda/linux-64::bowtie2==2.5.5=h63e9258_1
  - conda-forge/noarch::urllib3==2.7.0=pyhd8ed1ab_0
  - conda-forge/noarch::tabulate==0.10.0=pyhcf101f3_0
  - conda-forge/noarch::typing_extensions==4.16.0=pyhcf101f3_0
  - conda-forge/linux-64::pillow==12.3.0=py312h38079b3_4
  - bioconda/noarch::singlem==0.21.4=pyhdfd78af_0
  - conda-forge/noarch::typing-extensions==4.16.0=h69aa097_0
  - conda-forge/noarch::cpython==3.12.14=py312hd8ed1ab_3
  - conda-forge/linux-64::polars-runtime-32==1.40.1=py310h49dadd8_1
  - conda-forge/linux-64::numpy==2.5.3=py312he827f4e_0
  - conda-forge/linux-64::greenlet==3.5.5=py312h8285ef7_0
  - bioconda/linux-64::sorted_nearest==0.0.41=py312h0fa9677_0
  - conda-forge/linux-64::pyyaml==6.0.3=py312h8a5da7c_1
  - conda-forge/linux-64::markupsafe==3.0.3=py312h8a5da7c_1
  - conda-forge/noarch::zenodo_backpack==0.4.0=pyhd8ed1ab_0
  - conda-forge/noarch::cached_property==2.0.1=pyhcf101f3_0
  - conda-forge/noarch::extern==0.4.1=py_0
  - conda-forge/linux-64::cython==3.3.0=py312h03570ca_0
  - bioconda/noarch::pyranges==0.1.4=pyhdfd78af_0
  - conda-forge/linux-64::h5py==3.16.0=nompi_py312hfaa9938_104
  - conda-forge/noarch::squarify==0.4.3=py_0
  - conda-forge/noarch::idna==3.19=pyhcf101f3_0
  - conda-forge/noarch::python-dashing==0.1.0=pyhd8ed1ab_1
  - conda-forge/noarch::pip==26.2.1=pyh8b19718_0
  - conda-forge/linux-64::brotli-python==1.2.0=py312he9c40d5_4
  - bioconda/noarch::seqmagick==0.8.6=pyhdfd78af_0
  - conda-forge/linux-64::scikit-learn==1.9.1=np2py312h91ec553_1
  - conda-forge/noarch::pyparsing==3.3.2=pyhcf101f3_0
  - conda-forge/noarch::requests==2.34.2=pyhcf101f3_0
  - conda-forge/noarch::wheel==0.48.0=pyhd8ed1ab_0
  - conda-forge/noarch::cycler==0.12.1=pyhcf101f3_2
  - conda-forge/noarch::_python_abi3_support==1.0=hd8ed1ab_3
  - conda-forge/noarch::pytz==2026.5=pyh5ded981_0
  - conda-forge/noarch::charset-normalizer==3.5.1=pyhd8ed1ab_0
  - conda-forge/noarch::decorator==5.3.1=pyhd8ed1ab_0
  - conda-forge/linux-64::contourpy==1.3.3=py312h0a2e395_4
  - bioconda/noarch::taxtastic==1.0.1=pyhdfd78af_0
  - bioconda/linux-64::concoct==1.1.0=py312h245ed52_5
  - bioconda/noarch::bird_tool_utils_python==0.6.0=pyh7e72e81_0
  - conda-forge/noarch::sqlparse==0.5.5=pyhcf101f3_0
  - conda-forge/linux-64::kiwisolver==1.5.1=py312h9be0db6_1
  - bioconda/noarch::graftm==0.15.1=pyhdfd78af_0
  - conda-forge/noarch::jinxed==2.1.0=pyh8f84b5b_0
  - conda-forge/noarch::cloudpickle==3.1.2=pyhcf101f3_1
  - conda-forge/noarch::polars==1.40.1=pyh58ad624_1
  - conda-forge/noarch::nose==1.3.7=py_1006
  - conda-forge/noarch::tqdm==4.67.3=pyh8f84b5b_0
  - conda-forge/noarch::narwhals==2.27.1=pyh5ded981_0
  - conda-forge/linux-64::backports.zstd==1.7.0=py312h3f22e6b_1
  - conda-forge/noarch::importlib-metadata==9.0.1=pyhcf101f3_0
  - conda-forge/noarch::click==8.5.0=pyh5ded981_0
  - conda-forge/noarch::zipp==4.1.0=pyhcf101f3_0
  - conda-forge/linux-64::biopython==1.87=py312h4c3975b_0
  - conda-forge/noarch::hyperframe==6.1.0=pyhd8ed1ab_0
  - bioconda/noarch::fastalite==0.4.1=pyh7cba7a3_0
  - bioconda/noarch::dendropy==5.0.13=pyhdfd78af_0
  - conda-forge/linux-64::unicodedata2==17.0.1=py312h5cc1888_1
  - conda-forge/noarch::certifi==2026.7.22=pyhd8ed1ab_0
  - conda-forge/linux-64::simplejson==4.2.0=py312h5cc1888_0
  - conda-forge/linux-64::pyarrow-core==24.0.0=py312h2054cf2_0_cpu
  - conda-forge/noarch::blessed==1.49.0=pyh7c35ba6_0
  - conda-forge/noarch::python-dateutil==2.9.0.post0=pyhe01879c_2
  - conda-forge/noarch::natsort==8.4.0=pyhcf101f3_2
  - bioconda/linux-64::coverm==0.8.0=h750ce8b_0
  - conda-forge/noarch::cached-property==2.0.1=pyhcf101f3_0
  - conda-forge/linux-64::python==3.12.14=h5f976f7_3_cpython
  - bioconda/linux-64::ncls==0.0.70=py312h0fa9677_0
  - conda-forge/noarch::joblib==1.6.0=pyhcf101f3_0
  - bioconda/linux-64::megahit==1.2.9=haf24da9_8
  - conda-forge/noarch::hpack==4.2.0=pyhd8ed1ab_0
  - conda-forge/noarch::munkres==1.1.4=pyhd8ed1ab_1
  - conda-forge/linux-64::pyarrow==24.0.0=py312h7900ff3_0
  - conda-forge/linux-64::wcwidth==0.9.2=py311hd139983_0
  - conda-forge/linux-64::psycopg2==2.9.12=py312ha13dc4e_2
  - bioconda/linux-64::quast==5.3.0=py312pl5321hdcc493e_1
  - conda-forge/noarch::h2==4.4.1=pyhcf101f3_0
  - conda-forge/noarch::python-abi3==3.12=he1d15d4_3
  - conda-forge/linux-64::pandas==3.0.5=py312h8ecdadd_1
  - bioconda/linux-64::maxbin2==2.2.7=h503566f_8
  - conda-forge/noarch::pygtrie==2.6.0=pyhd8ed1ab_0
unsuccessful initial attempt using frozen solve. Retrying with flexible solve.
Solving environment: unsuccessful attempt using repodata from current_repodata.json, retrying with next repodata source.
Collecting package metadata (repodata.json): \ Retrying (Retry(total=2, connect=None, read=None, redirect=None, status=None)) after connection broken by 'ReadTimeoutError("HTTPSConnectionPool(host='conda.anaconda.org', port=443): Read timed out. (read timeout=60.0)")': /bioconda/linux-64/repodata.json.zst
```

## 25/11/2026

A versão que eu tinha baixado deu uns erros ebaaa vamos tentar mais uma vez com ```conda create -n binette_checkm2 -c conda-forge -c bioconda python=3.12 binette=1.2.1 checkm2=1.1.0 -y```. Acho que deu certo..... apareceu as versões dos dois programas agora. Vamos baixar o banco de dados com ```mkdir -p /labgenomaarea2/valentina.pavelecini/databases/CheckM2``` e ```checkm2 database --download --path /labgenomaarea2/valentina.pavelecini/databases/CheckM2```. Baixou da silva:

```
(/labgenomaarea2/valentina.pavelecini/conda_envs/binette_checkm2) valentina.pavelecini@pantanal:/labgenomaarea2/valentina.pavelecini/EHI/checkm/Maxbin2$ checkm2 database --download \
> --path /labgenomaarea2/valentina.pavelecini/databases/CheckM2
[11/25/2026 09:03:44 AM] INFO: Command: Download database. Checking internal path information.
[11/25/2026 09:03:47 AM] INFO: Downloading https://zenodo.org/api/records/14897628/files/checkm2_database.tar.gz/content to /labgenomaarea2/valentina.pavelecini/databases/CheckM2/checkm2_database.tar.gz.
100%|████████████████████████████████████████████████████████████████████████████| 1.74G/1.74G [16:22<00:00, 1.77MiB/s]
[11/25/2026 09:20:10 AM] INFO: Extracting files from archive...
[11/25/2026 09:21:38 AM] INFO: Verifying version and checksums...
[11/25/2026 09:22:10 AM] INFO: Verification success.
[11/25/2026 09:22:50 AM] INFO: Diamond DATABASE downloaded successfully! Consider running <checkm2 testrun> to verify everything works.
```

Deu problema de memória RAM! eba! Vou pedir memória no tmux com ```srun -N 1 -n 1 -c 4 -t 4:00:00 --mem=16G --pty bash -i``` e é os guri.
Tá agora foi. E vamos de rodar o CheckM2.

BASE=/labgenomaarea2/valentina.pavelecini/EHI

```
checkm2 predict \
    --input "/labgenomaarea2/valentina.pavelecini/EHI/maxbin/maxbin2_bins" \
    --output-directory "/labgenomaarea2/valentina.pavelecini/EHI/checkm/Maxbin2/CheckM2_results" \
    --threads 4 \
    --lowmem \
    --database_path "/labgenomaarea2/valentina.pavelecini/databases/CheckM2/CheckM2_database/uniref100.KO.1.dmnd" \
    -x fa
```

```
[11/25/2026 10:38:56 AM] INFO: Running CheckM2 version 1.1.0
[11/25/2026 10:38:56 AM] INFO: Custom database path provided for predict run. Checking database at /labgenomaarea2/valentina.pavelecini/databases/CheckM2/CheckM2_database/uniref100.KO.1.dmnd...
[11/25/2026 10:39:04 AM] INFO: Running quality prediction workflow with 4 threads.
[11/25/2026 10:39:06 AM] INFO: Running in low-memory mode.
/labgenomaarea2/valentina.pavelecini/conda_envs/binette_checkm2/lib/python3.12/site-packages/checkm2/../sklearn/base.py:525: InconsistentVersionWarning: Trying to unpickle estimator MinMaxScaler from version 1.6.1 when using version 1.9.1. This might lead to breaking code or invalid results. Use at your own risk. For more info please refer to:
https://scikit-learn.org/stable/model_persistence.html#security-maintainability-limitations
  warnings.warn(
[11/25/2026 10:39:06 AM] INFO: Calling genes in 71 bins with 4 threads:
    Finished processing 71 of 71 (100.00%) bins.
[11/25/2026 10:47:31 AM] INFO: Calculating metadata for 71 bins with 4 threads:
    Finished processing 71 of 71 (100.00%) bin metadata.
[11/25/2026 10:47:33 AM] INFO: Annotating input genomes with DIAMOND using 4 threads
[11/25/2026 11:07:09 AM] INFO: Processing DIAMOND output
[11/25/2026 11:07:10 AM] INFO: Predicting completeness and contamination using ML models.
[11/25/2026 11:07:16 AM] INFO: Parsing all results and constructing final output table.
[11/25/2026 11:07:16 AM] INFO: CheckM2 finished successfully.
```

Descobri que vou ter que repetir umas 3 etapas oh my god bro

## 09/12/2026

Dia de repetir o que já fizemos! Quem não ama?
Criamos uma sessão nova no tmux chamada ```megahit_remake``` com os parâmetros ```srun -N 1 -n 1 -c 24 -t 6:00:00 --pty bash -i```. Também criamos uns diretórios novos para as coisas que teremos que refazer: ```EHIremake/EHIremake/megahit/assembly```. Dentro de assembly terá pastas que são criadas automaticamente, uma para cada amostra. E rodamos o megahit dnv né:

### PM-1-A
```
megahit \
    -t 24 \
    --verbose \
    --min-contig-len 1500 \
    -1 /labgenomaarea2/valentina.pavelecini/EHI/filtrados/TF-2587-PM-1-A_R1.fastq.gz \
    -2 /labgenomaarea2/valentina.pavelecini/EHI/filtrados/TF-2587-PM-1-A_R2.fastq.gz \
    -o /labgenomaarea2/valentina.pavelecini/EHI/EHIremake/megahit/assembly/PM-1-A \
    &> /labgenomaarea2/valentina.pavelecini/EHI/EHIremake/megahit/assembly/megahit.log
```
Resultado: 1747 contigs, total 5786503 bp, min 1500 bp, max 61272 bp, avg 3312 bp, N50 3449 bp

### PM-5-A
```
megahit \
    -t 24 \
    --verbose \
    --min-contig-len 1500 \
    -1 /labgenomaarea2/valentina.pavelecini/EHI/filtrados/TF-2587-PM-5-A_S7_L001_R1.fastq.gz \
    -2 /labgenomaarea2/valentina.pavelecini/EHI/filtrados/TF-2587-PM-5-A_S7_L001_R2.fastq.gz \
    -o /labgenomaarea2/valentina.pavelecini/EHI/EHIremake/megahit/assembly/PM-5-A \
    &> /labgenomaarea2/valentina.pavelecini/EHI/EHIremake/megahit/assembly/megahit_PM-5-A.log
```

Resultado: 4208 contigs, total 15074842 bp, min 1500 bp, max 169192 bp, avg 3582 bp, N50 4024 bp



### RF-1-B
```
megahit \
    -t 24 \
    --verbose \
    --min-contig-len 1500 \
    -1 /labgenomaarea2/valentina.pavelecini/EHI/filtrados/TF-2587-RF-1-B_S1_L001_R1.fastq.gz \
    -2 /labgenomaarea2/valentina.pavelecini/EHI/filtrados/TF-2587-RF-1-B_S1_L001_R2.fastq.gz \
    -o /labgenomaarea2/valentina.pavelecini/EHI/EHIremake/megahit/assembly/RF-1-B \
    &> /labgenomaarea2/valentina.pavelecini/EHI/EHIremake/megahit/assembly/megahit_RF-1-B.log
```

Próximos comandos:


### RF-2-B
```
megahit \
    -t 24 \
    --verbose \
    --min-contig-len 1500 \
    -1 /labgenomaarea2/valentina.pavelecini/EHI/filtrados/TF-2587-RF-2-B_S2_L001_R1.fastq.gz \
    -2 /labgenomaarea2/valentina.pavelecini/EHI/filtrados/TF-2587-RF-2-B_S2_L001_R2.fastq.gz \
    -o /labgenomaarea2/valentina.pavelecini/EHI/EHIremake/megahit/assembly/RF-2-B \
    &> /labgenomaarea2/valentina.pavelecini/EHI/EHIremake/megahit/assembly/megahit_RF-2-B.log
```

### RF-4-B 
```
megahit \
    -t 24 \
    --verbose \
    --min-contig-len 1500 \
    -1 /labgenomaarea2/valentina.pavelecini/EHI/filtrados/TF-2587-RF-4-B_S3_L001_R1.fastq.gz \
    -2 /labgenomaarea2/valentina.pavelecini/EHI/filtrados/TF-2587-RF-4-B_S3_L001_R2.fastq.gz \
    -o /labgenomaarea2/valentina.pavelecini/EHI/EHIremake/megahit/assembly/RF-4-B \
    &> /labgenomaarea2/valentina.pavelecini/EHI/EHIremake/megahit/assembly/megahit_RF-4-B.log
 ```

### RF-5-B
```
megahit \
    -t 24 \
    --verbose \
    --min-contig-len 1500 \
    -1 /labgenomaarea2/valentina.pavelecini/EHI/filtrados/TF-2587-RF-5-B_S4_L001_R1.fastq.gz \
    -2 /labgenomaarea2/valentina.pavelecini/EHI/filtrados/TF-2587-RF-5-B_S4_L001_R2.fastq.gz \
    -o /labgenomaarea2/valentina.pavelecini/EHI/EHIremake/megahit/assembly/RF-5-B \
    &> /labgenomaarea2/valentina.pavelecini/EHI/EHIremake/megahit/assembly/megahit_RF-5-B.log
```


## 11/12/2026

Ermm atualizações: na reunião com o Felipe ele disse que não preciso refazer os coassemblys. Na última etapa, rodamos o CheckM2 e criamos em ```/labgenomaarea2/valentina.pavelecini/EHI/checkm/Maxbin2/CheckM2_results``` as saídas. Deu certo ! :P agora vamos repetir com o Metabat2 e o Semibin2:

Maxbin2: (concluído)
```
checkm2 predict \
    --input "/labgenomaarea2/valentina.pavelecini/EHI/maxbin/maxbin2_bins" \
    --output-directory "/labgenomaarea2/valentina.pavelecini/EHI/checkm/Maxbin2/CheckM2_results" \
    --threads 4 \
    --lowmem \
    --database_path "/labgenomaarea2/valentina.pavelecini/databases/CheckM2/CheckM2_database/uniref100.KO.1.dmnd" \
    -x fa
```
Alta qualidade: 9
Qualidade intermediária: 7
Demais bins: 55

Metabat2: (concluído)
```
checkm2 predict \
    --input "/labgenomaarea2/valentina.pavelecini/EHI/metabat/metabat2_bins" \
    --output-directory "/labgenomaarea2/valentina.pavelecini/EHI/checkm/MetaBAT2/CheckM2_results" \
    --threads 4 \
    --lowmem \
    --database_path "/labgenomaarea2/valentina.pavelecini/databases/CheckM2/CheckM2_database/uniref100.KO.1.dmnd" \
    -x fa
```
Alta qualidade: 17
Qualidade intermediária: 13
Demais bins: 72
Excluídos: 1 (bin.unbinned)

Semibin2:
```
checkm2 predict \
    --input "/labgenomaarea2/valentina.pavelecini/EHI/semibin2/bins/descompactados" \
    --output-directory "/labgenomaarea2/valentina.pavelecini/EHI/checkm/SemiBin2/CheckM2_results" \
    --threads 4 \
    --lowmem \
    --database_path "/labgenomaarea2/valentina.pavelecini/databases/CheckM2/CheckM2_database/uniref100.KO.1.dmnd" \
    -x fa
```
Alta qualidade: 18
Qualidade intermediária: 16
Demais bins: 111



Obs: precisei criar um diretório porque os arquivos de input estavam compactados: ```mkdir -p /labgenomaarea2/valentina.pavelecini/EHI/semibin2/bins/descompactados```, e depois descompactamos e enviamos estes novos arquivos para esta pasta:
```
find /labgenomaarea2/valentina.pavelecini/EHI/semibin2/bins/output_bins/ \
-maxdepth 1 -type f -name '*.fa.gz' \
-exec sh -c 'for arquivo do nome=$(basename "$arquivo" .gz); gzip -dc "$arquivo" > "/labgenomaarea2/valentina.pavelecini/EHI/semibin2/bins/descompactados/$nome"; done' sh {} +
```

### Binette

```
binette \
    --bin_dirs \
        /labgenomaarea2/valentina.pavelecini/EHI/maxbin/maxbin2_bins \
        /labgenomaarea2/valentina.pavelecini/EHI/metabat/metabat2_bins_binette \
        /labgenomaarea2/valentina.pavelecini/EHI/semibin2/bins/descompactados \
    --contigs /labgenomaarea2/valentina.pavelecini/EHI/Megahit/coassembly/final.contigs.fa \
    --outdir /labgenomaarea2/valentina.pavelecini/EHI/binette/refinement_50_10 \
    --prefix EHI_binette \
    --threads 24 \
    --min_completeness 50 \
    --max_contamination 10 \
    --checkm2_db /labgenomaarea2/valentina.pavelecini/databases/CheckM2/CheckM2_database/uniref100.KO.1.dmnd \
    --low_mem
```

# 4.1 Taxonomic annotation

## 16/12/2026
Hoje é dia de etapa nova. Eba!
Vamos começar comprimindo os arquivos de .fa para .fa.gz numa pasta nova, ```/labgenomaarea2/valentina.pavelecini/EHI/binette/final_bins_gz```:

```
mkdir -p /labgenomaarea2/valentina.pavelecini/EHI/binette/final_bins_gz

for arquivo in /labgenomaarea2/valentina.pavelecini/EHI/binette/refinement_50_10/final_bins/*.fa
do
   gzip -c "$arquivo" > /labgenomaarea2/valentina.pavelecini/EHI/binette/final_bins_gz/"$(basename "$arquivo").gz"
done
```

A documentação do GTDB-TK recomenda instalar um env novo, então faremos isso como aparece lá:
```
# using conda
conda create -n gtdbtk-2.9.0 -c conda-forge -c bioconda gtdbtk=2.9.0
```

Criamos um diretório novo para o reference data com ```mkdir gtdbtk``` e baixamos os dados com ```wget https://data.gtdb.ecogenomic.org/releases/latest/auxillary_files/gtdbtk_package/full_package/gtdbtk_data.tar.gz```
...Tá dando previsão de 24h 17m pra baixar.... oh my god bro.

Vamos criar uma sessão nova com 24 horas pra poder rodar esse download com: ```tmux new -s gtdbtk``` e ```srun -N 1 -n 1 -c 1 -t 25:00:00 --pty bash -i```


## 21/12/2026

Por algum motivo não salvou os registros que eu tinha feito do GTDBTK mas no fim deu erro pq faltou espaço né gente quem não ama. Vamos solicitar uma alocação nova com ```srun -N 1 -n 1 -c 1 --mem=170G -t 6:00:00 --pty bash -i``` e novo comando:

```
gtdbtk classify_wf \
    --genome_dir /labgenomaarea2/valentina.pavelecini/EHI/binette/refinement_50_10/final_bins \
    --extension fa \
    --out_dir /labgenomaarea2/valentina.pavelecini/EHI/gtdbtk/taxonomicannotation \
    --prefix EHI_binette \
    --cpus 1 \
    --gplace_max_memory 150G \
    &> /labgenomaarea2/valentina.pavelecini/EHI/gtdbtk/taxonomicannotation/gtdbtk.log
```
Erros: não reconheceu --skip_ani_screen

Sucesso:
```
[2026-12-21 11:36:41] INFO: GTDB-Tk v2.9.0
[2026-12-21 11:36:41] INFO: gtdbtk classify_wf --genome_dir /labgenomaarea2/valentina.pavelecini/EHI/binette/refinement>
[2026-12-21 11:36:41] INFO: Using GTDB-Tk reference data version r232: /labgenomaarea2/valentina.pavelecini/EHI/gtdbtk/>
[2026-12-21 11:36:42] INFO: Calculating all vs all ANI with skani v0.4.0.
[2026-12-21 11:42:14] INFO: Capturing skani results.
[2026-12-21 11:42:15] INFO: skani hits of 9 genome(s) not assigned by the ANI screen saved to: /labgenomaarea2/valentin>
[2026-12-21 11:42:15] INFO: Summary of results saved to: /labgenomaarea2/valentina.pavelecini/EHI/gtdbtk/taxonomicannot>
[2026-12-21 11:42:15] INFO: 9 genome(s) have been classified using the ANI pre-screening step.
[2026-12-21 11:42:15] INFO: Done.
[2026-12-21 11:42:15] INFO: Identifying marker genes in 34 genome(s).
[2026-12-21 11:42:15] INFO: Identifying markers in 34 genomes with 1 threads.
[2026-12-21 11:42:16] TASK: Running Prodigal V2.6.3 to identify genes.
^M==> Processed 0/34 genomes (0%) |               | [?genome/s, ETA ?]^M==> Processed 1/34 genomes (3%) |▍             >
[2026-12-21 11:48:06] TASK: Identifying TIGRFAM protein families.
^M==> Processed 0/34 genomes (0%) |               | [?genome/s, ETA ?]^M==> Processed 1/34 genomes (3%) |▍             >
[2026-12-21 11:49:56] TASK: Identifying Pfam protein families.
^M==> Processed 0/34 genomes (0%) |               | [?genome/s, ETA ?]^M==> Processed 1/34 genomes (3%) |▍             >
[2026-12-21 11:50:01] INFO: Annotations done using HMMER 3.4 (Aug 2023).
[2026-12-21 11:50:01] TASK: Summarising identified marker genes.
^M==> Processed 0/34 genomes (0%) |               | [?genome/s, ETA ?]^M==> Processed 7/34 genomes (21%) |███          >
[2026-12-21 11:50:02] INFO: Done.
[2026-12-21 11:50:03] INFO: Aligning markers in 34 genomes with 1 CPUs.
[2026-12-21 11:50:03] INFO: Processing 34 genomes identified as bacterial.
[2026-12-21 11:51:25] INFO: Read concatenated alignment for 189,801 GTDB genomes.
[2026-12-21 11:51:25] TASK: Generating concatenated alignment for each marker.
^M==> Processed 0/34 genomes (0%) |               | [?genome/s, ETA ?]^M==> Processed 10/34 genomes (29%) |████▍       >
[2026-12-21 11:51:26] TASK: Aligning 120 identified markers using hmmalign 3.4 (Aug 2023).
^M==> Processed 0/120 markers (0%) |               | [?marker/s, ETA ?]^M==> Processed 1/120 markers (1%) |▏           >
[2026-12-21 11:51:53] TASK: Masking columns of bacterial multiple sequence alignment using canonical mask.
^M==> Processed 0/189833 sequences (0%) |               | [?sequence/s, ETA ?]^M==> Processed 210/189833 sequences (0%)>
[2026-12-21 11:53:18] INFO: Masked bacterial alignment from 41,084 to 5,010 AAs.
[2026-12-21 11:53:18] INFO: 3 bacterial user genomes have amino acids in <10.0% of columns in filtered MSA.
[2026-12-21 11:53:18] INFO: Creating concatenated alignment for 189,830 bacterial GTDB and user genomes.
[2026-12-21 11:54:24] INFO: Creating concatenated alignment for 29 bacterial user genomes.
[2026-12-21 11:54:25] INFO: Done.
[2026-12-21 11:54:26] TASK: Placing 29 bacterial genomes into reference tree with gplace using 1 CPUs (be patient).
[2026-12-21 11:54:27] INFO: gplace version: 0.1.2
^M==> .^M==> Step 1 of 7: Starting gplace.^M==> Step 2 of 7: Reading user alignment.^M==> Step 2 of 7: Reading user ali>
[2026-12-21 12:48:36] TASK: Traversing tree to determine classification method.
^M==> Processed 0/29 genomes (0%) |               | [?genome/s, ETA ?]^M                                               >
[2026-12-21 12:48:37] INFO: 0 genome(s) have been classified using skani and gplace.
[2026-12-21 12:48:37] WARNING: 7 of 40 genomes have a warning (see summary file).
[2026-12-21 12:48:37] INFO: Note that Tk classification mode is insufficient for publication of new taxonomic designati>
[2026-12-21 12:48:37] INFO: Done.
[2026-12-21 12:48:38] INFO: Removing intermediate files.
[2026-12-21 12:48:38] INFO: Intermediate files removed.
[2026-12-21 12:48:38] INFO: Done.
```
Criou um arquivo .tsv chamando ```EHI_binette.bac120.summary.tsv```que contém as espécies categorizadas.

# Functional annotation

Vamos usar o comando que está na documentação do DRAM1 pra baixá-lo em um novo env:
```
wget https://raw.githubusercontent.com/WrightonLabCSU/DRAM/master/environment.yaml
conda env create -f environment.yaml -n DRAM
git clone https://github.com/WrightonLabCSU/DRAM.git
pip install -e .
```
Obs: fiz merda e instalei dentro de /labgenomaarea2/valentina.pavelecini/EHI/gtdbtk/taxonomicannotation/DRAM mas azar.
Deu erro aí mas preciso mussar. Adeus.

## 22/12/2026
Vamos recomeçar FODA-SE. Diretório novo do DRAM ```mkdir -p /labgenomaarea2/valentina.pavelecini/EHI/DRAM1```, puxar infos do env dentro da pasta DRAM ```wget https://raw.githubusercontent.com/WrightonLabCSU/DRAM/master/environment.yaml``` e ```conda env create -f /labgenomaarea2/valentina.pavelecini/EHI/DRAM1/environment.yaml -p /labgenomaarea2/valentina.pavelecini/conda_envs/DRAM1``` e ```git clone https://github.com/WrightonLabCSU/DRAM.git```
