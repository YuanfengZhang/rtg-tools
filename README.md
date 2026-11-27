# RTG Tools

Copyright (c) 2018 Real Time Genomics Ltd

This software is provided under the Simplified BSD License. See
[LICENSE.txt](LICENSE.txt)

## Introduction

RTG Tools is a subset of
[RTG Core](https://github.com/RealTimeGenomics/rtg-core)
that includes several useful utilities for dealing with VCF files and
sequence data.  Probably the most interesting is the `vcfeval`
command which performs sophisticated comparison of VCF files.

Conventional tools attempt comparison by directly comparing variant
positions, alleles, and genotypes, however they are inherently unable
to deal with differences in representation that commonly arise,
particularly when dealing with complex variants or when comparing
variants produced by different callers.  More details are in this
presentation on
[slideshare](http://www.slideshare.net/GenomeInABottle/140127-rtg-vcfeval-vcf-comparison-tool)
and this manuscript on
[bioRxiv](http://biorxiv.org/content/early/2015/08/02/023754).
Comparison approaches based on normalization or decomposition can
alleviate these problem but often fail to deal with more complex
situations.

RTG `vcfeval` performs variant comparison at the haplotype level, that
is, it determines whether the genotypes asserted in the VCFs under
comparison result in the same genomic sequence when applied to the
reference genome.  This in itself is a non-trivial problem and naive
approaches face a combinatorial explosion to determine the most
accurate analysis.  To date, no other tool is capable of performing
this analysis as accurately and as fast as RTG `vcfeval`.  RTG
developed `vcfeval` for in-house use in 2010, and through our
collaborations we found this tool to be highly useful outside of
RTG. RTG vcfeval outputs VCF files containing the results of
comparison, summary metrics, and ROC curve data files.

In conjunction with `vcfeval`, the `rocplot` command provides an easy
way to interactively examine the ROC curves from one or more `vcfeval`
runs as an aid to selecting appropriate scoring attributes and
filtering thresholds. A quick screen capture is shown below:

![rocplot-screencap](rocplot-screencap.gif)

In order to encourage wider adoption of best-practise methods for
variant comparison and benchmarking, Real Time Genomics made RTG Tools
freely available, and now this includes the source code under an OSI
approved open source licence.  RTG Tools are mature, well tested, and
under ongoing development.

RTG Tools is available pre-packaged directly from our
[website](http://realtimegenomics.com/products/rtg-tools/), or follow
the instructions below to build from this repository.

If you have a need for variant calling or metagenomics analysis,
please consider our full analysis suite
[RTG Core](http://realtimegenomics.com/products/rtg-core/).


## Support

A user manual is included within the installation in both PDF and HTML
versions. These may also be viewed
online ([HTML](https://realtimegenomics.github.io/rtg-tools/index.html),
[PDF](https://cdn.rawgit.com/RealTimeGenomics/rtg-tools/master/installer/resources/tools/RTGOperationsManual.pdf)).

You can use the commands in RTG Tools to format your own reference
datasets, or download common
[pre-formatted references](http://realtimegenomics.com/news/pre-formatted-reference-datasets/)
from our website.

An
[rtg-users](https://groups.google.com/a/realtimegenomics.com/forum/#!forum/rtg-users)
discussion group is now available for general questions, tips, and
other discussions.

To be informed of new software releases, subscribe to the low-traffic
[rtg-announce](https://groups.google.com/a/realtimegenomics.com/forum/#!forum/rtg-announce)
group.

---

## Prerequisites for building from source

* Java 11 or later
* apache ant 1.9 or later

## Check out source code for RTG Tools

    $ git clone https://github.com/RealTimeGenomics/rtg-tools.git
    $ cd rtg-tools

## Compile / run unit tests

    $ ant runalltests

## Build RTG Tools package

To build the RTG Tools package which can be locally installed and run:

    $ ant zip-nojre

This will create an installation zip file under `dist`.

## Installation

Uncompress the installation zip:

    $ cd /my/install/dir/
    $ unzip /path/to/rtg-tools/dist/rtg-tools-VERSION-nojre.zip

Follow the instructions contained in the `README.txt`. This build will
use the system Java by default, so ensure that it is Java 11 or
later.

For a quick demonstration of the features of RTG Tools for simulation
and VCF processing on data generated from scratch, run the
`demo-tools.sh` script contained in the scripts subdirectory of the
installation directory:

    $ cd /my/install/dir/rtg-tools-VERSION/
    $ ./scripts/demo-tools.sh $PWD/rtg


## Explicit sex chromosome inheritance policy (XY branch)

This fork adds an opt-in policy to `mendelian`. With no new options, the
upstream SDF-driven behavior is unchanged. Build provenance starts at commit
`f72c7991210776631b2ee36b8038a64b45deb6da`, whose product version is 3.13;
this checkout does not have a 3.13 tag.

```sh
java -jar build/rtg-tools.jar mendelian -i calls.vcf.gz -t reference.sdf \
  --pedigree family.ped --child-sex male --par-dir regions --ypar-masked \
  -o annotated.vcf.gz
```

`--child-sex` accepts `male`, `female`, or `unknown`. Unknown sex excludes
sex chromosome records, while autosomal checking continues. Known pedigree
sex must agree with a known CLI sex. Multiple children require consistent,
known pedigree sex. The model assumes an XX mother and an XY father.
`--ypar-masked` is a pure flag: omit it for false; `--ypar-masked=false`
is an error. It declares the calling workflow, not a validated property of
the VCF or reference. It requires valid region resources. Explicit mode
rejects `--lenient`, phasing, strict-missing ploidy, and aggregate output.
Missing genotypes are never replaced with reference genotypes.

The region directory must contain exactly one match for each of
`*chrX_PAR.bed[.gz]`, `*chrX_nonPAR.bed[.gz]`,
`*chrY_PAR.bed[.gz]`, and `*chrY_nonPAR.bed[.gz]`.
Coordinates are zero-based, half-open; chromosome aliases X/chrX and Y/chrY
are supported. Empty, invalid, or overlapping intervals are errors. Gaps
remain unclassified, never filled by complement. An optional
`par_regions.tsv` has header `chrom<TAB>start<TAB>end<TAB>region` and rows
such as `chrX<TAB>10000<TAB>2781479<TAB>PAR1`. Its fourth column is PAR1 or
PAR2. These canonical spans only name PAR intervals already eligible under
the BED files; they do not add coverage. Without this file the labels are
X_PAR and Y_PAR, never numbered by BED fragment order. Resources must match
the assembly; GRCh38 coordinates cannot be reused for CHM13.

| Domain | Required genotypes | Native transmission |
| --- | --- | --- |
| X PAR, declared masked | father 2, mother 2, child 2 | one allele from each parent |
| X PAR, not declared masked | none | excluded |
| Y PAR | none | always excluded |
| Male X nonPAR | mother 2, child 1 | maternal only |
| Female X nonPAR | father 1, mother 2, child 2 | distinct child allele contributions |
| Male Y nonPAR | father 1, child 1 | paternal only |
| Female Y nonPAR | none | unsupported |

Only required members contribute to missingness, ploidy checks and the
nonreference gate. Homozygous pseudo-diploid haploid calls are collapsed
only in the calculation view. Original GT is retained, and nonparticipating
parents do not receive MCP annotations. Haploid heterozygosity is excluded,
not counted as a Mendelian violation. Complete reference spans must remain
inside one domain; pure insertions use their anchor. Symbolic/breakend
variants are unsupported. This is a native genotype consistency checker,
not a haplotype replay algorithm: it does not equate differently represented
multi-record events. Diploid inheritance uses RTG's original
`checkDiploidChild`; single-parent inheritance explicitly selects its source.

Explicit mode writes INFO XY_STATUS, XY_REASON and XY_REGION. Status is
consistent, violation, not_evaluable or unsupported. Only female_y_nonpar,
unsupported_variant and unsupported_replay map to unsupported. Other
exclusions are not_evaluable. A successful check has reason pass; a failed
native transmission has mendelian_violation. MCV marks evaluated violations;
MCU records exclusions. MCP identifies required members with invalid ploidy.
Excluded and all-required-reference records do not enter the denominator.
The XY summary contains a region/status/reason/count table and an eligible,
violation and violation-rate line (NA when there are no eligible records).
The separately labeled legacy summary covers non-XY records only.
Autosomal records use the unchanged SDF-driven upstream checking path. They
do not receive XY fields or contribute to the XY summary denominator. For a multi-child record, every required
trio must be eligible before the record contributes to the denominator.
If every required trio is eligible, any native trio violation makes the
record a violation. Otherwise the record is excluded and receives the
highest-priority exclusion reason across its trios, independent of pedigree
iteration order; it does not receive MCV.

Run focused tests with `ant -Dtest.class=com.rtg.vcf.mendelian.XyPolicyTest
runtest` and the unchanged CLI regression with
`ant -Dtest.class=com.rtg.vcf.mendelian.MendeliannessCheckerTest runtest`.
