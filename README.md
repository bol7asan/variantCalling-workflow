## Variant Calling workflow following GATK best practices

WDL workflow for germline short variant discovery: bwa mem, MarkDuplicates,
read groups, BQSR, then HaplotypeCaller in GVCF mode and joint genotyping over
the samples.

Alignment through per-sample calling is scattered over `fastq_dirs`; genotyping
runs once over the cohort. GVCF mode means samples sequenced later can be added
and the cohort genotyped again without recalling the earlier ones.

### Requirements

A WDL engine (Cromwell or miniwdl), the `ngsmo` conda environment the tasks
activate, and a GATK resource bundle: the reference fasta with a bwa index, and
the known-sites VCFs with their `.tbi` indexes.

### Running

```
miniwdl check gatk_variant.wdl
cp inputs.json my_run.json     # fill in the paths
miniwdl run gatk_variant.wdl --input my_run.json
```

or with Cromwell:

```
java -jar cromwell.jar run gatk_variant.wdl --inputs my_run.json
```

Set `intervals` to the capture kit BED for exome data; leave it out for whole
genomes.

### Not implemented

Somatic calling, and variant filtering after genotyping (VQSR needs more
samples than an exome batch, so hard filters are the usual choice here).
