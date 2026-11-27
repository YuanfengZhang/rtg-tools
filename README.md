# RTG Tools

Copyright (c) 2018 Real Time Genomics Ltd

This software is provided under the Simplified BSD License. See [LICENSE.txt](LICENSE.txt)

## Introduction

RTG Tools is a subset of [RTG Core](https://github.com/RealTimeGenomics/rtg-core) that includes several useful utilities for dealing with VCF files and sequence data.  Probably the most interesting is the `vcfeval` command which performs sophisticated comparison of VCF files.

Conventional tools attempt comparison by directly comparing variant positions, alleles, and genotypes, however they are inherently unable to deal with differences in representation that commonly arise, particularly when dealing with complex variants or when comparing variants produced by different callers.  More details are in this presentation on [slideshare](http://www.slideshare.net/GenomeInABottle/140127-rtg-vcfeval-vcf-comparison-tool) and this manuscript on [bioRxiv](http://biorxiv.org/content/early/2015/08/02/023754). Comparison approaches based on normalization or decomposition can alleviate these problem but often fail to deal with more complex situations.

RTG `vcfeval` performs variant comparison at the haplotype level, that is, it determines whether the genotypes asserted in the VCFs under comparison result in the same genomic sequence when applied to the reference genome.  This in itself is a non-trivial problem and naive approaches face a combinatorial explosion to determine the most accurate analysis.  To date, no other tool is capable of performing this analysis as accurately and as fast as RTG `vcfeval`.  RTG developed `vcfeval` for in-house use in 2010, and through our collaborations we found this tool to be highly useful outside of RTG. RTG vcfeval outputs VCF files containing the results of comparison, summary metrics, and ROC curve data files.

In conjunction with `vcfeval`, the `rocplot` command provides an easy way to interactively examine the ROC curves from one or more `vcfeval` runs as an aid to selecting appropriate scoring attributes and filtering thresholds. A quick screen capture is shown below:

![rocplot-screencap](rocplot-screencap.gif)

In order to encourage wider adoption of best-practise methods for variant comparison and benchmarking, Real Time Genomics made RTG Tools freely available, and now this includes the source code under an OSI approved open source licence.  RTG Tools are mature, well tested, and under ongoing development.

RTG Tools is available pre-packaged directly from our [website](http://realtimegenomics.com/products/rtg-tools/), or follow the instructions below to build from this repository.

If you have a need for variant calling or metagenomics analysis, please consider our full analysis suite [RTG Core](http://realtimegenomics.com/products/rtg-core/).


## Support

A user manual is included within the installation in both PDF and HTML versions. These may also be viewed online ([HTML](https://realtimegenomics.github.io/rtg-tools/index.html), [PDF](https://cdn.rawgit.com/RealTimeGenomics/rtg-tools/master/installer/resources/tools/RTGOperationsManual.pdf)).

You can use the commands in RTG Tools to format your own reference datasets, or download common [pre-formatted references](http://realtimegenomics.com/news/pre-formatted-reference-datasets/) from our website.

An [rtg-users](https://groups.google.com/a/realtimegenomics.com/forum/#!forum/rtg-users) discussion group is now available for general questions, tips, and other discussions.

To be informed of new software releases, subscribe to the low-traffic [rtg-announce](https://groups.google.com/a/realtimegenomics.com/forum/#!forum/rtg-announce) group.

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

Follow the instructions contained in the `README.txt`. This build will use the system Java by default, so ensure that it is Java 11 or later.

For a quick demonstration of the features of RTG Tools for simulation and VCF processing on data generated from scratch, run the `demo-tools.sh` script contained in the scripts subdirectory of the installation directory:

    $ cd /my/install/dir/rtg-tools-VERSION/
    $ ./scripts/demo-tools.sh $PWD/rtg


## Explicit sex chromosome inheritance policy (XY branch)

### 1. XY Mendelian evaluation model

The small-variant model assumes an XX mother and an XY father. Diploid inheritance requires one allele copy from each parent. For a male child, the X nonPAR allele must come from the mother, and the Y nonPAR allele must come from the father. Female X nonPAR requires the paternal allele and a maternal allele to account for different child allele copies.

X PAR can be evaluated as diploid only when Y PAR masking was part of the workflow that produced the calls. Y PAR is excluded to avoid duplicate counting. A masked FASTA does not prove the alignment or calling history of an existing VCF. The child and each parent needed for the check must have complete genotypes with the expected number of allele copies. At least one of these people must carry a nonreference allele. A parent who does not contribute an allele in that region is ignored when deciding whether the record can be checked.

| Domain | Required genotypes | Transmission |
| --- | --- | --- |
| X PAR, masked declaration | mother 2, father 2, child 2 | one copy from each parent |
| X PAR, no declaration | none | excluded |
| Y PAR | none | always excluded |
| Male X nonPAR | mother 2, child 1 | maternal only |
| Female X nonPAR | mother 2, father 1, child 2 | different child copies from each parent |
| Male Y nonPAR | father 1, child 1 | paternal only |
| Female Y nonPAR | none | unsupported |

### 2. Original upstream implementation at f72c7991

All excerpts in this subsection are from original commit `f72c7991`, before the XY changes. In [`src/main/java/com/rtg/vcf/mendelian/MendeliannessChecker.java`](https://github.com/YuanfengZhang/rtg-tools/blob/f72c7991210776631b2ee36b8038a64b45deb6da/src/main/java/com/rtg/vcf/mendelian/MendeliannessChecker.java), `getSexMemo()` reads the reference SDF and selects automatic ploidy:

```java
sexMemo = new SexMemo(reader, ReferencePloidy.AUTO);
```

[`src/main/java/com/rtg/reference/ReferenceGenome.java`](https://github.com/YuanfengZhang/rtg-tools/blob/f72c7991210776631b2ee36b8038a64b45deb6da/src/main/java/com/rtg/reference/ReferenceGenome.java) reads SDF `reference.txt` when available. Automatic mode falls back to a diploid configuration when the file is absent:

```java
} else if (ref.exists()) {
  final InputStreamReader isr = new InputStreamReader(new BufferedInputStream(new FileInputStream(ref)));
  r = new BufferedReader(isr);
} else {
  r = new BufferedReader(new StringReader(REFERENCE_DEFAULT_DIPLOID));
}
```

[`src/main/java/com/rtg/reference/SexMemo.java`](https://github.com/YuanfengZhang/rtg-tools/blob/f72c7991210776631b2ee36b8038a64b45deb6da/src/main/java/com/rtg/reference/SexMemo.java) looks up the expected number of allele copies for each sex. For regions configured as duplicates, it treats the first reference region as diploid and assigns no allele copies to the second. Sequence names alone do not supply this reference configuration.

In [`src/main/java/com/rtg/vcf/mendelian/MendeliannessAnnotator.java`](https://github.com/YuanfengZhang/rtg-tools/blob/f72c7991210776631b2ee36b8038a64b45deb6da/src/main/java/com/rtg/vcf/mendelian/MendeliannessAnnotator.java), `expectedPloidy()` selects a PAR rule using the midpoint:

```java
final int pos = locus.getStart() + locus.getLength() / 2;
for (Pair<RegionRestriction, Ploidy> region : mParPloidy[sample]) {
  if (region.getA().contains(locus.getSequenceName(), pos)) {
    return expectedPloidy(region.getB());
  }
}
```

This can select one domain even when the full reference allele crosses a boundary or gap. The original `hasBadCallPloidy()` checks all samples with known sex, including a parent not needed for a particular XY transmission. Default checking rejects a diploid call where haploid is expected. `--Xstrict-missing` extends ploidy checking to missing calls; it does not select which parent must contribute an allele.

The original constructor couples both lenient behaviors:

```java
mMissingAsRef = lenient;
mAllowHomozygousAsHaploid = lenient;
```

The same original class implements missing-to-reference replacement in `referenceFix()`:

```java
if (mMissingAsRef && VcfUtils.isMissingGt(vcfGenotype)) {
  return REFERENCE_GENOTYPES[expectedPloidy(locus, column)];
}
```

Thus `--lenient` cannot permit homozygous pseudo-diploid calls while preserving missingness. Original `checkHaploidChild()` also infers a parent partly from genotype lengths rather than taking an explicit transmission source. These are limitations for the model above; upstream already has sex chromosome support when its reference configuration is supplied.

### 3. XY implementation, CLI and outputs

This fork adds an opt-in policy to `mendelian`. With no new options, the upstream SDF-driven behavior is unchanged. Build provenance starts at commit `f72c7991`, whose product version is 3.13; this checkout does not have a 3.13 tag.

```sh
rtg format -o reference.sdf reference.fa
rtg mendelian -i calls.vcf.gz -t reference.sdf \
  --pedigree family.ped --child-sex male --par-dir regions --ypar-masked \
  -o annotated.vcf.gz
```

#### Inputs and options

Run the installed RTG package on PATH. The VCF, FASTA and BED files must use the same assembly. RTG still needs an SDF, but the new XY mode uses `--child-sex` and the BED files to choose the inheritance rule. Other chromosomes keep the original SDF-based behavior.

- Use `--child-sex male`, `female` or `unknown`. Unknown sex skips X and Y but still checks autosomes. The model assumes an XX mother and an XY father.
- PED sample names must match the VCF. Without `--pedigree`, RTG reads family information from the VCF header. Known child sex must agree with the command line. If checking several children, their PED sex must be known and identical.
- Add `--ypar-masked` only when the calls were generated with Y PAR masked. Otherwise omit it: nonPAR can still be checked, but X PAR is skipped. The flag takes no value, so `--ypar-masked=false` is invalid. It does not verify the calling history.
- `--par-dir` and `--ypar-masked` require `--child-sex`. Masked mode also requires valid BED resources. Missing `--par-dir` skips XY records; an invalid supplied directory causes an error.
- This mode cannot be combined with `--lenient`, phasing, strict-missing ploidy or aggregate output. Missing calls remain missing.

#### Region files

The BED directory needs one file for each suffix: `chrX_PAR.bed`, `chrX_nonPAR.bed`, `chrY_PAR.bed` and `chrY_nonPAR.bed`. Filename prefixes and gzip compression are allowed. BED coordinates are zero-based and half-open. Empty, invalid or overlapping intervals cause an error. X/chrX and Y/chrY are accepted aliases. Uncovered positions remain unclassified; use coordinates for the correct assembly.

An optional `par_regions.tsv` names PAR1 and PAR2. It has tab-separated columns `chrom`, `start`, `end`, `region`, including a header, with PAR1 or PAR2 in the last column. It only labels existing BED coverage. Without it, labels are X_PAR and Y_PAR; BED row order never determines PAR numbering.

#### Which records are checked?

Only the child and the contributing parent or parents need valid calls. A homozygous diploid call such as `1/1` can be treated internally as haploid `1` where one copy is expected; the output GT stays unchanged. Missing required calls, wrong ploidy and haploid heterozygotes are excluded, not counted as inheritance violations. At least one participating person must carry a nonreference allele.

The full REF span must fit within one region; insertions use their anchor. Symbolic alleles and breakends are unsupported, and symbolic INFO/END is not interpreted. RTG checks each record's genotypes, so it cannot match equivalent changes represented by different sets of records.

Diploid checks reuse `checkDiploidChild`; single-parent checks use the selected parent's `Genotype.contains()`. Implementation: [`85826e0d`](https://github.com/YuanfengZhang/rtg-tools/commit/85826e0d53e152bdbb33dab61dfcb383d61c327d), with BED handling in [`XyPolicy.java`](https://github.com/YuanfengZhang/rtg-tools/blob/85826e0d53e152bdbb33dab61dfcb383d61c327d/src/main/java/com/rtg/vcf/mendelian/XyPolicy.java). These changes add no cross-record normalization, vcfeval replay, reference masking, realignment, genotype calling or GQ/DP thresholds.

#### Results and counts

| Field | Meaning |
| --- | --- |
| `XY_STATUS` | `consistent` or `violation` for checked records; `not_evaluable` or `unsupported` for excluded records |
| `XY_REASON` | Why the record passed, failed or was excluded; successful checks use `pass`, inheritance failures use `mendelian_violation` |
| `XY_REGION` | X/Y PAR or nonPAR, with PAR1/PAR2 when named by the manifest; otherwise `unclassified` |
| `MCV` / `MCU` | Evaluated violation / excluded record |
| `MCP` | Invalid ploidy in a person needed for the check |

Female Y nonPAR and unsupported variants or replay are marked `unsupported`; other exclusions use `not_evaluable`. The code below shows the fixed order used to choose a reason when several exclusions apply. Parents not needed for a check do not receive MCP annotations.

The XY summary lists counts by region, status and reason. Its error rate is E/N: N is the number of eligible records and E the number of violations. Excluded and all-reference records do not count toward N. If N is zero, the rate is NA. Autosomes retain the original checks, receive no XY fields, and appear in a separate legacy summary.

For several children, a record counts only if every trio is eligible. Any trio violation then makes the record a violation. If any trio is excluded, the whole record is excluded, receives no MCV, and increases neither N nor E. A fixed reason priority makes this independent of family processing order.

By default, RTG processes FILTER `PASS` or `.` records. Add `--all-records` to include filtered records.


The implementation changes the following files at accepted commit `85826e0d`; `Genotype.java`, `SexMemo.java` and `ReferenceGenome.java` are unchanged.

- [`src/main/java/com/rtg/vcf/mendelian/MendeliannessChecker.java`](https://github.com/YuanfengZhang/rtg-tools/blob/85826e0d53e152bdbb33dab61dfcb383d61c327d/src/main/java/com/rtg/vcf/mendelian/MendeliannessChecker.java): Modified: registers and validates the explicit CLI options, constructs the policy and passes it to the annotator.
- [`src/main/java/com/rtg/vcf/mendelian/MendeliannessAnnotator.java`](https://github.com/YuanfengZhang/rtg-tools/blob/85826e0d53e152bdbb33dab61dfcb383d61c327d/src/main/java/com/rtg/vcf/mendelian/MendeliannessAnnotator.java): Modified: checks agreement between pedigree sex and command-line sex, selects X and Y records, checks only required genotypes, reuses native transmission operations and keeps XY counters separate from the legacy path.
- [`src/main/java/com/rtg/vcf/mendelian/XyPolicy.java`](https://github.com/YuanfengZhang/rtg-tools/blob/85826e0d53e152bdbb33dab61dfcb383d61c327d/src/main/java/com/rtg/vcf/mendelian/XyPolicy.java): Added: loads and validates BED resources and optional PAR names, classifies full supported reference spans, and selects exclusion reasons and their stable priority.
- [`src/test/java/com/rtg/vcf/mendelian/XyPolicyTest.java`](https://github.com/YuanfengZhang/rtg-tools/blob/85826e0d53e152bdbb33dab61dfcb383d61c327d/src/test/java/com/rtg/vcf/mendelian/XyPolicyTest.java): Added: tests the combinations of region, child sex and masking declaration, required-only genotypes, pseudo-diploid handling, resource validation, conflicts between command-line and pedigree sex and family-order-independent exclusions.

The following excerpts are copied verbatim from the accepted source, not pseudocode.

The CLI registers two value-taking options and a value-free masking declaration. The validator at lines 132-136 separately rejects `--ypar-masked=...`, including false. Source: [`src/main/java/com/rtg/vcf/mendelian/MendeliannessChecker.java:123-125`](https://github.com/YuanfengZhang/rtg-tools/blob/85826e0d53e152bdbb33dab61dfcb383d61c327d/src/main/java/com/rtg/vcf/mendelian/MendeliannessChecker.java#L123-L125).

```java
    mFlags.registerOptional("child-sex", String.class, "SEX", "explicit sex chromosome policy: male, female or unknown").setCategory(SENSITIVITY_TUNING);
    mFlags.registerOptional("par-dir", File.class, "DIR", "directory containing the four explicit sex chromosome BED files").setCategory(INPUT_OUTPUT);
    mFlags.registerOptional("ypar-masked", "declare that calls were generated with Y PAR masked (not a validation)").setCategory(SENSITIVITY_TUNING);
```

Only explicit X/Y records return through the new evaluator. Other records continue into the existing ploidy and Mendelian checks; their tags and genotype interpretation are not reclassified by an XY adapter. Source: [`src/main/java/com/rtg/vcf/mendelian/MendeliannessAnnotator.java:517-524`](https://github.com/YuanfengZhang/rtg-tools/blob/85826e0d53e152bdbb33dab61dfcb383d61c327d/src/main/java/com/rtg/vcf/mendelian/MendeliannessAnnotator.java#L517-L524).

```java
    if (mXyPolicy != null && XyPolicy.chromosome(rec.getSequenceName()).matches("[XY]")) {
      annotateExplicit(rec);
      return;
    }
    ++mTotalRecords;
    final boolean badPloidy = hasBadCallPloidy(rec);
    final Consistency mendelianness = checkMendelianness(rec);
    mLastWasInconsistent = badPloidy ? Consistency.INCONSISTENT : mendelianness;
```

An expected allele count of zero means that the person is not needed for this inheritance check. Before checking inheritance, the code looks for missing alleles only in the child and the parent or parents needed for that region. Source: [`src/main/java/com/rtg/vcf/mendelian/MendeliannessAnnotator.java:556-562`](https://github.com/YuanfengZhang/rtg-tools/blob/85826e0d53e152bdbb33dab61dfcb383d61c327d/src/main/java/com/rtg/vcf/mendelian/MendeliannessAnnotator.java#L556-L562).

```java
          final List<String> calls = rec.getFormat(VcfUtils.FORMAT_GENOTYPE);
          for (int k = 0; k < 3; ++k) {
            if (expected[k] == 0) { continue; }
            final Genotype raw = new Genotype(calls.get(indices[k]));
            if (raw.incomplete()) { excluded = "required_gt_missing"; break; }
            gt[k] = raw;
          }
```

Where one allele copy is expected, a homozygous two-copy call becomes a one-copy genotype only in the internal array. A heterozygous call in that position excludes the record. MCP is assigned only to the person needed for the check whose call has invalid ploidy; the output GT field is not rewritten. Source: [`src/main/java/com/rtg/vcf/mendelian/MendeliannessAnnotator.java:568-575`](https://github.com/YuanfengZhang/rtg-tools/blob/85826e0d53e152bdbb33dab61dfcb383d61c327d/src/main/java/com/rtg/vcf/mendelian/MendeliannessAnnotator.java#L568-L575).

```java
              if (expected[k] == 1 && raw.length() == 2) {
                if (!raw.homozygous()) { bad = "haploid_heterozygous"; }
                else { gt[k] = new Genotype(new int[]{raw.get(0)}); }
              } else if (raw.length() != expected[k]) { bad = "unexpected_ploidy"; }
              if (bad != null) {
                if (excluded == null || bad.equals("haploid_heterozygous")) { excluded = bad; }
                if (mAnnotate) { rec.setFormatAndSample(FORMAT_PLOIDY, ploidyMessage(expected[k]), indices[k]); }
              }
```

The new code chooses the contributing parent from the child’s sex and region, rather than inferring that parent from genotype length. Diploid cases call the original `checkDiploidChild()` unchanged, while checks involving one parent use the existing operation to test whether that parent carries the child’s allele. Source: [`src/main/java/com/rtg/vcf/mendelian/MendeliannessAnnotator.java:581-588`](https://github.com/YuanfengZhang/rtg-tools/blob/85826e0d53e152bdbb33dab61dfcb383d61c327d/src/main/java/com/rtg/vcf/mendelian/MendeliannessAnnotator.java#L581-L588).

```java
          final Consistency status;
          if (expected[0] == 0 || expected[1] == 0) {
            // Explicit source selection: never infer the contributing parent from GT length.
            final Genotype parent = expected[0] == 0 ? gt[1] : gt[0];
            status = parent.contains(gt[2].get(0)) == TRUE ? Consistency.CONSISTENT : Consistency.INCONSISTENT;
          } else {
            status = checkDiploidChild(gt[0], gt[1], gt[2]);
          }
```

If different trios exclude the same record for different reasons, the code chooses the reason using a fixed priority, regardless of which family is processed first. This choice does not change whether any trio follows the inheritance rule. Source: [`src/main/java/com/rtg/vcf/mendelian/XyPolicy.java:138-146`](https://github.com/YuanfengZhang/rtg-tools/blob/85826e0d53e152bdbb33dab61dfcb383d61c327d/src/main/java/com/rtg/vcf/mendelian/XyPolicy.java#L138-L146).

```java
  /** Stable exclusion priority across required trios, independent of pedigree iteration. */
  static String preferReason(String current, String candidate) {
    if (current == null) { return candidate; }
    final List<String> priority = java.util.Arrays.asList("unknown_child_sex", "missing_region_resources",
      "boundary_crossing", "unclassified_region", "y_par_excluded", "par_requires_ypar_masked",
      "female_y_nonpar", "unsupported_variant", "unsupported_replay", "required_gt_missing",
      "haploid_heterozygous", "unexpected_ploidy", "all_required_reference");
    return priority.indexOf(candidate) < priority.indexOf(current) ? candidate : current;
  }
```

XY summary counts use separate counters. The following legacy summary is explicitly labeled non-XY, and records sent through the XY branch never increment its `mTotalRecords` counter. Source: [`src/main/java/com/rtg/vcf/mendelian/MendeliannessAnnotator.java:641-646`](https://github.com/YuanfengZhang/rtg-tools/blob/85826e0d53e152bdbb33dab61dfcb383d61c327d/src/main/java/com/rtg/vcf/mendelian/MendeliannessAnnotator.java#L641-L646).

```java
      out.println("XY_REGION\tXY_STATUS\tXY_REASON\tRECORDS");
      mXyCounts.forEach((key, value) -> out.println(key + "\t" + value));
      out.println("XY eligible=" + mXyEligible + " violations=" + mXyViolations
        + " violation-rate=" + (mXyEligible == 0 ? "NA" : Utils.realFormat((double) mXyViolations / mXyEligible, 6)));
    }
    if (mXyPolicy != null) { out.println("Legacy summary scope: non-XY records only"); }
```

Run focused tests with `ant -Dtest.class=com.rtg.vcf.mendelian.XyPolicyTest runtest` and the unchanged CLI regression with `ant -Dtest.class=com.rtg.vcf.mendelian.MendeliannessCheckerTest runtest`.

## Usage

### Build and select the XY version

Use the XY branch of this fork, not an upstream RTG Tools package: the upstream package does not include these options. Java 11 or later and Apache Ant 1.9 or later are required. Commit `85826e0d` contains the implementation described above. The commands below build an installation package in the cloned repository’s `dist` directory; the filename ends in `-nojre.zip`. Unpack that archive and use its `rtg` launcher.

```sh
git clone --branch XY https://github.com/YuanfengZhang/rtg-tools.git rtg-tools-xy
cd rtg-tools-xy
ant zip-nojre
mkdir -p installed
for archive in dist/*-nojre.zip; do
  [ -f "$archive" ] || exit 1
  unzip "$archive" -d installed
done
```

The installation archive contains a versioned directory. Set `RTG` to the `rtg` executable inside that directory before running the remaining examples. Replace the example directory name with the one produced by your build.

```sh
RTG="$PWD/installed/rtg-tools-VERSION/rtg"
"$RTG" version
"$RTG" mendelian --help
```

### Prepare the reference and create an SDF

Use `bedtools maskfasta` with the assembly-matched Y PAR BED to generate a YPARmasked FASTA, then index it with `samtools faidx`. Keep the reference assembly and contig names consistent with the VCF and BED files. Use the exact FASTA used to align and call the trio, including its masking choices. Convert that FASTA to RTG's SDF format; SDF is required even though the explicit XY rules use the child sex and BED files. Set `ASSEMBLY=CHM13` for CHM13 inputs.

```sh
ASSEMBLY=GRCh38
"$RTG" format -o "references/$ASSEMBLY/reference.sdf" "references/$ASSEMBLY/reference.fa"
```

### Prepare the trio VCF and pedigree

Obtain the merged, multisample trio VCF from your joint-calling or validated VCF-merging workflow. It must contain the mother, father and child as separate sample columns with GT fields, using the same assembly and reference as the SDF. This command does not call variants or reconcile incompatible representations between independently called VCFs. Do not replace missing genotypes with reference calls just to make a record evaluable. Use your workflow's compressed VCF as `trio.vcf.gz` in the examples.

Create `family.ped` from the actual family relationships. PED columns are family ID, individual ID, father ID, mother ID, sex and phenotype; individual IDs must exactly match the VCF sample names. Zero means an unknown parent, sex 1 means male, sex 2 means female, and phenotype -9 means missing. The example uses sample names `father`, `mother` and `child` and a male child. Change the names and child sex to match your data; do not infer relationships from column order.

```sh
cat > family.ped <<'PED'
FAM father 0 0 1 -9
FAM mother 0 0 2 -9
FAM child father mother 1 -9
PED
```

### Obtain the BED files

Obtain the four XY BED files (X PAR, X nonPAR, Y PAR and Y nonPAR) from the assembly-specific XY directory in the official [GIAB genome stratifications v3.6 release](https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/genome-stratifications/v3.6/). Use the directory matching the VCF and reference assembly, and keep assemblies in separate directories.

No manifest is needed to run the check. Without one, PAR records are labeled X_PAR or Y_PAR. If you need PAR1 and PAR2 labels, create an assembly-specific `par_regions.tsv` in the selected BED directory using independently verified canonical PAR coordinates. Its tab-separated header must be `chrom`, `start`, `end`, `region`; each row uses zero-based, half-open coordinates and PAR1 or PAR2 in the last column. The manifest only names PAR spans already covered by the four BED files. It cannot add coverage, fill gaps or change inheritance rules. Do not assign PAR numbers by BED row order.

### Run the check and read the outputs

Set `ASSEMBLY` to the assembly selected above. Set `--child-sex` to `male`, `female` or `unknown`; it must agree with known pedigree sex. Unknown sex excludes X and Y records but leaves autosomal checking active. `--par-dir` must point to that assembly's directory containing exactly the four matching BED files. This first command makes no Y PAR masking declaration, so X PAR is excluded while supported nonPAR records can still be checked.

```sh
"$RTG" mendelian \
  -i trio.vcf.gz \
  -t "references/$ASSEMBLY/reference.sdf" \
  --pedigree family.ped \
  --child-sex male \
  --par-dir "regions/$ASSEMBLY" \
  -o trio.xy.vcf.gz \
  > trio.xy.summary.txt
```

Only if the original alignment and calling workflow used Y PAR masking, add the value-free `--ypar-masked` flag. This enables the X PAR diploid rule; Y PAR remains excluded. For unmasked calling, omit the flag entirely. Do not use `--ypar-masked=false` or add `--lenient`: explicit mode rejects both, and missing calls must remain missing.

```sh
"$RTG" mendelian \
  -i trio.vcf.gz \
  -t "references/$ASSEMBLY/reference.sdf" \
  --pedigree family.ped \
  --child-sex male \
  --par-dir "regions/$ASSEMBLY" \
  --ypar-masked \
  -o trio.xy.masked.vcf.gz \
  > trio.xy.masked.summary.txt
```

The output VCF carries XY_STATUS, XY_REASON and XY_REGION on records processed by the explicit XY policy. MCV marks evaluated violations, MCU records exclusions, and MCP identifies invalid ploidy in people needed for the check. The summary reports counts by region, status and reason, followed by the eligible-record count, violation count and their ratio; the ratio is NA when no records are eligible. Excluded records do not enter that denominator. Autosomal records retain upstream checks and appear only in the separately labeled legacy summary. By default, only records with FILTER PASS or `.` are processed; add `--all-records` if filtered records should also be checked. See the policy section above for the full exclusion order and multi-child counting rules.
