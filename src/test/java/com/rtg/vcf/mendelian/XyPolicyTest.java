package com.rtg.vcf.mendelian;

import java.io.File;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.util.Collections;
import java.util.zip.GZIPOutputStream;

import com.rtg.relation.Family;
import com.rtg.relation.GenomeRelationships;
import com.rtg.util.io.TestDirectory;
import com.rtg.vcf.VcfRecord;
import com.rtg.vcf.header.MetaType;
import com.rtg.vcf.header.VcfHeader;
import com.rtg.vcf.header.VcfNumber;

import junit.framework.TestCase;

/** Tests explicit domains independently of SDF reference.txt and lenient mode. */
public class XyPolicyTest extends TestCase {
  private static void write(File dir, String name, String text) throws IOException {
    Files.write(new File(dir, name).toPath(), text.getBytes(StandardCharsets.UTF_8));
  }

  private static void beds(File dir) throws IOException {
    for (String chr : new String[]{"X", "Y"}) {
      write(dir, "chr" + chr + "_PAR.bed", "chr" + chr + "\t0\t10\nchr" + chr + "\t90\t100\n");
      write(dir, "chr" + chr + "_nonPAR.bed", "chr" + chr + "\t10\t50\nchr" + chr + "\t60\t90\n");
    }
  }

  private static VcfRecord record(String chr, int start, String ref, String alt, String... calls) {
    final VcfRecord rec = new VcfRecord(chr, start, ref).setNumberOfSamples(3).addAltCall(alt);
    for (String call : calls) { rec.addFormatAndSample("GT", call); }
    return rec;
  }

  private static MendeliannessAnnotator annotator(String sex, XyPolicy policy) throws Exception {
    final GenomeRelationships ped = new GenomeRelationships();
    ped.addGenome("father", GenomeRelationships.SEX_MALE);
    ped.addGenome("mother", GenomeRelationships.SEX_FEMALE);
    ped.addGenome("child", sex);
    ped.addParentChild("father", "child"); ped.addParentChild("mother", "child");
    final MendeliannessAnnotator annotator = new MendeliannessAnnotator(Collections.singleton(new Family(ped, "father", "mother", "child")), null, null, true, false, false);
    annotator.setXyPolicy(policy);
    final VcfHeader header = new VcfHeader();
    header.addSampleName("father").addSampleName("mother").addSampleName("child");
    header.addFormatField("GT", MetaType.STRING, new VcfNumber("1"), "Genotype");
    annotator.updateHeader(header);
    return annotator;
  }

  private static void expect(MendeliannessAnnotator annotator, VcfRecord rec, String status, String reason) {
    final String gt = rec.getFormat("GT").toString();
    annotator.annotate(rec);
    assertEquals(status, rec.getInfo("XY_STATUS"));
    assertEquals(reason, rec.getInfo("XY_REASON"));
    assertEquals(gt, rec.getFormat("GT").toString());
  }

  public void testRequiredOnlyAndTransmission() throws Exception {
    try (TestDirectory dir = new TestDirectory()) {
      beds(dir);
      final MendeliannessAnnotator male = annotator(GenomeRelationships.SEX_MALE, new XyPolicy("male", dir, true));
      expect(male, record("X", 20, "A", "C", ".", "0/1", "1"), "consistent", "pass");
      expect(male, record("X", 20, "A", "C", "1/1", "0/0", "1"), "violation", "mendelian_violation");
      expect(male, record("Y", 20, "A", "C", "1/1", "0/1", "1/1"), "consistent", "pass");
      expect(male, record("Y", 20, "A", "C", "0", "1/1", "0"), "not_evaluable", "all_required_reference");
      expect(male, record("Y", 20, "A", "C", "0", ".", "1"), "violation", "mendelian_violation");
      expect(male, record("X", 20, "A", "C", "1", "./1", "1"), "not_evaluable", "required_gt_missing");
      final VcfRecord wrong = record("X", 20, "A", "C", "0/1", "0/1", "0/1");
      expect(male, wrong, "not_evaluable", "haploid_heterozygous");
      assertEquals(".", wrong.getFormat("MCP").get(0));
      final MendeliannessAnnotator female = annotator(GenomeRelationships.SEX_FEMALE, new XyPolicy("female", dir, true));
      expect(female, record("X", 20, "A", "C", "1", "0/0", "1/1"), "violation", "mendelian_violation");
      expect(female, record("X", 20, "A", "C", "1/1", "0/0", "0/1"), "consistent", "pass");
      expect(female, record("Y", 20, "A", "C", "1", ".", "1"), "unsupported", "female_y_nonpar");
      expect(male, record("X", 20, "A", "<DEL>", "1", "0/1", "1"), "unsupported", "unsupported_variant");
    }
  }

  public void testRegionMatrixAndManifest() throws Exception {
    try (TestDirectory dir = new TestDirectory()) {
      beds(dir);
      write(dir, "par_regions.tsv", "chrom\tstart\tend\tregion\nchrX\t0\t10\tPAR1\nX\t90\t100\tPAR2\nY\t0\t10\tPAR1\nY\t90\t100\tPAR2\n");
      for (String sex : new String[]{"male", "female", "unknown"}) {
        for (boolean masked : new boolean[]{false, true}) {
          final XyPolicy p = new XyPolicy(sex, dir, masked);
          for (String chr : new String[]{"X", "Y"}) {
            for (int start : new int[]{1, 20, 91}) {
              final String region = p.region(record(chr, start, "A", "C", "0/1", "0/1", "0/1"));
              final String expected = start == 20 ? chr + "_nonPAR" : chr + "_PAR" + (start == 1 ? "1" : "2");
              assertEquals(expected, region);
              final String excluded = p.exclusion(region);
              if (sex.equals("unknown")) { assertEquals("unknown_child_sex", excluded); }
              else if (chr.equals("Y") && start != 20) { assertEquals("y_par_excluded", excluded); }
              else if (chr.equals("X") && start != 20 && !masked) { assertEquals("par_requires_ypar_masked", excluded); }
              else if (chr.equals("Y") && sex.equals("female")) { assertEquals("female_y_nonpar", excluded); }
              else { assertNull(excluded); }
            }
          }
        }
      }
      final XyPolicy p = new XyPolicy("male", dir, true);
      assertEquals("boundary_crossing", p.region(record("X", 9, "AA", "A", "0/1", "0/1", "1")));
      assertEquals("X_PAR1", p.region(record("X", 9, "A", "AAA", "0/1", "0/1", "0/1")));
      assertEquals("boundary_crossing", p.region(record("X", 49, "AA", "A", "1", "0/1", "1")));
      assertEquals("unclassified", p.region(record("X", 55, "A", "C", "1", "0/1", "1")));
    }
  }

  public void testGzipValidationAndUnknown() throws Exception {
    try (TestDirectory dir = new TestDirectory()) {
      beds(dir);
      final File bed = new File(dir, "chrX_PAR.bed");
      try (GZIPOutputStream gzip = new GZIPOutputStream(Files.newOutputStream(new File(dir, "chrX_PAR.bed.gz").toPath()))) { gzip.write(Files.readAllBytes(bed.toPath())); }
      try { new XyPolicy("male", dir, true); fail(); } catch (IOException e) { assertTrue(e.getMessage().contains("Ambiguous")); }
      Files.delete(bed.toPath());
      assertEquals("X_PAR", new XyPolicy("male", dir, true).region(record("X", 1, "A", "C", "0/1", "0/1", "0/1")));
      final MendeliannessAnnotator unknown = annotator(null, new XyPolicy("unknown", dir, false));
      expect(unknown, record("X", 20, "A", "C", "0/1", "0/1", "0/1"), "not_evaluable", "unknown_child_sex");

      write(dir, "chrY_nonPAR.bed", "Y\t5\t50\n");
      try { new XyPolicy("male", dir, true); fail(); } catch (IOException e) { assertTrue(e.getMessage().contains("Overlapping")); }
    }
    try { new XyPolicy("male", null, true); fail(); } catch (IOException e) { assertTrue(e.getMessage().contains("requires")); }
    assertEquals("missing_region_resources", new XyPolicy("male", null, false).exclusion("unclassified"));
  }
  public void testCliAndPedigreeConflicts() throws Exception {
    final com.rtg.launcher.MainResult flag = com.rtg.launcher.MainResult.run(new MendeliannessChecker(), "--child-sex", "male", "--ypar-masked=false", "-i", "unused.vcf", "-t", "unused.sdf");
    assertTrue(flag.rc() != 0);
    assertTrue(flag.err().contains("does not accept a value"));
    try { annotator(GenomeRelationships.SEX_FEMALE, new XyPolicy("male", null, false)); fail(); }
    catch (com.rtg.util.diagnostic.NoTalkbackSlimException e) { assertTrue(e.getMessage().contains("conflicts")); }
  }

  public void testMultipleFamiliesStableReason() throws Exception {
    try (TestDirectory dir = new TestDirectory()) {
      beds(dir);
      for (boolean reverse : new boolean[]{false, true}) {
        final GenomeRelationships ped = new GenomeRelationships();
        for (String suffix : new String[]{"", "2"}) {
          ped.addGenome("father" + suffix, GenomeRelationships.SEX_MALE);
          ped.addGenome("mother" + suffix, GenomeRelationships.SEX_FEMALE);
          ped.addGenome("child" + suffix, GenomeRelationships.SEX_MALE);
          ped.addParentChild("father" + suffix, "child" + suffix);
          ped.addParentChild("mother" + suffix, "child" + suffix);
        }
        final java.util.Set<Family> families = new java.util.LinkedHashSet<>();
        for (String suffix : reverse ? new String[]{"2", ""} : new String[]{"", "2"}) {
          families.add(new Family(ped, "father" + suffix, "mother" + suffix, "child" + suffix));
        }
        final MendeliannessAnnotator a = new MendeliannessAnnotator(families, null, null, true, false, false);
        a.setXyPolicy(new XyPolicy("male", dir, true));
        final VcfHeader header = new VcfHeader();
        for (String name : new String[]{"father", "mother", "child", "father2", "mother2", "child2"}) { header.addSampleName(name); }
        header.addFormatField("GT", MetaType.STRING, new VcfNumber("1"), "Genotype");
        a.updateHeader(header);
        for (String firstChild : new String[]{"0/1", "1"}) {
          final VcfRecord rec = new VcfRecord("X", 20, "A").setNumberOfSamples(6).addAltCall("C");
          for (String gt : new String[]{".", "0/0", firstChild, ".", "./1", "1"}) { rec.addFormatAndSample("GT", gt); }
          expect(a, rec, "not_evaluable", "required_gt_missing");
          assertNull(rec.getInfo("MCV"));
        }
        final java.io.ByteArrayOutputStream bytes = new java.io.ByteArrayOutputStream();
        a.printSummary(new java.io.PrintStream(bytes));
        assertTrue(bytes.toString().contains("XY eligible=0 violations=0 violation-rate=NA"));
      }
    }
  }

}
