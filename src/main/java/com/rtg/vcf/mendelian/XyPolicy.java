package com.rtg.vcf.mendelian;

import java.io.BufferedReader;
import java.io.File;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.util.ArrayList;
import java.util.Comparator;
import java.util.List;
import java.util.zip.GZIPInputStream;
import java.io.InputStreamReader;

import com.rtg.reference.Sex;
import com.rtg.vcf.VcfRecord;

/** Explicit BED-backed inheritance domains; gaps are never inferred by complement. */
final class XyPolicy {
  final Sex mSex;
  final boolean mMasked;
  private final List<Interval> mIntervals = new ArrayList<>();
  private final List<Interval> mNames = new ArrayList<>();
  private final boolean mResources;

  static final class Interval {
    final String mChr;
    final int mStart;
    final int mEnd;
    final String mRegion;
    Interval(String chr, int start, int end, String region) {
      mChr = chr; mStart = start; mEnd = end; mRegion = region;
    }
  }

  static String chromosome(String chr) {
    return chr.startsWith("chr") ? chr.substring(3) : chr;
  }

  XyPolicy(String sex, File dir, boolean masked) throws IOException {
    mSex = "male".equals(sex) ? Sex.MALE : "female".equals(sex) ? Sex.FEMALE : Sex.EITHER;
    mMasked = masked;
    mResources = dir != null;
    if (masked && dir == null) { throw new IOException("--ypar-masked requires --par-dir"); }
    if (dir != null) {
      final File[] files = dir.listFiles();
      if (files == null) { throw new IOException("Cannot read --par-dir: " + dir); }
      for (String chr : new String[]{"X", "Y"}) {
        for (String type : new String[]{"PAR", "nonPAR"}) {
          File selected = null;
          for (File f : files) {
            if (f.getName().matches(".*chr" + chr + "_" + type + "\\.bed(\\.gz)?")) {
              if (selected != null) { throw new IOException("Ambiguous BED files for " + chr + " " + type); }
              selected = f;
            }
          }
          if (selected == null) { throw new IOException("Missing BED for chr" + chr + "_" + type); }
          load(selected, chr, chr + "_" + type, mIntervals);
        }
      }
      validateOverlap(mIntervals);
      final File names = new File(dir, "par_regions.tsv");
      if (names.exists()) { load(names, null, null, mNames); validateOverlap(mNames); }
    }
  }

  private static void validateOverlap(List<Interval> intervals) throws IOException {
    intervals.sort(Comparator.comparing((Interval i) -> i.mChr).thenComparingInt(i -> i.mStart));
    Interval previous = null;
    for (Interval i : intervals) {
      if (previous != null && previous.mChr.equals(i.mChr) && previous.mEnd > i.mStart) {
        throw new IOException("Overlapping XY intervals");
      }
      previous = i;
    }
  }

  private static void load(File file, String chr, String region, List<Interval> destination) throws IOException {
    int count = 0;
    try (BufferedReader reader = new BufferedReader(new InputStreamReader(file.getName().endsWith(".gz")
        ? new GZIPInputStream(Files.newInputStream(file.toPath())) : Files.newInputStream(file.toPath()), StandardCharsets.UTF_8))) {
      String line;
      while ((line = reader.readLine()) != null) {
        if (line.trim().isEmpty() || line.startsWith("#") || line.startsWith("track ") || line.startsWith("browser ")) { continue; }
        final String[] fields = line.split("\\s+");
        if (chr == null && fields.length >= 3 && (fields[1].equals("start") || fields[1].equals("start0"))) { continue; }
        try {
          if (fields.length < (chr == null ? 4 : 3)) { throw new IllegalArgumentException(); }
          final String c = chromosome(fields[0]);
          final int start = Integer.parseInt(fields[1]);
          final int end = Integer.parseInt(fields[2]);
          if (start < 0 || end <= start || !(c.equals("X") || c.equals("Y")) || chr != null && !c.equals(chr)) { throw new IllegalArgumentException(); }
          final String label = chr == null ? c + "_" + fields[3] : region;
          if (chr == null && (!label.matches("[XY]_PAR[12]") || !label.startsWith(c + "_"))) { throw new IllegalArgumentException(); }
          destination.add(new Interval(c, start, end, label));
          ++count;
        } catch (IllegalArgumentException e) { throw new IOException("Invalid interval in " + file + ": " + line, e); }
      }
    }
    if (count == 0) { throw new IOException("Empty interval file: " + file); }
  }

  /** Full reference span; a pure insertion has a one-base VCF anchor. */
  String region(VcfRecord rec) {
    final String chr = chromosome(rec.getSequenceName());
    if (!chr.equals("X") && !chr.equals("Y")) { return "autosome"; }
    final int start = rec.getStart();
    final int end = start + rec.getRefCall().length();
    String region = null;
    int covered = start;
    for (Interval i : mIntervals) {
      if (!i.mChr.equals(chr) || i.mEnd <= start || i.mStart >= end) { continue; }
      if (i.mStart > covered || region != null && !region.equals(i.mRegion)) { return "boundary_crossing"; }
      region = i.mRegion;
      covered = Math.max(covered, i.mEnd);
    }
    if (region == null) { return "unclassified"; }
    if (covered < end) { return "boundary_crossing"; }
    if (region.endsWith("_PAR")) {
      for (Interval i : mNames) {
        if (i.mChr.equals(chr) && i.mStart <= start && i.mEnd >= end) { return i.mRegion; }
      }
    }
    return region;
  }

  String exclusion(String region) {
    if (region.equals("autosome")) { return null; }
    if (mSex == Sex.EITHER) { return "unknown_child_sex"; }
    if (!mResources) { return "missing_region_resources"; }
    if (region.equals("boundary_crossing")) { return "boundary_crossing"; }
    if (region.equals("unclassified")) { return "unclassified_region"; }
    if (region.startsWith("Y_PAR")) { return "y_par_excluded"; }
    if (region.startsWith("X_PAR") && !mMasked) { return "par_requires_ypar_masked"; }
    if (region.equals("Y_nonPAR") && mSex == Sex.FEMALE) { return "female_y_nonpar"; }
    return null;
  }

  /** Stable exclusion priority across required trios, independent of pedigree iteration. */
  static String preferReason(String current, String candidate) {
    if (current == null) { return candidate; }
    final List<String> priority = java.util.Arrays.asList("unknown_child_sex", "missing_region_resources",
      "boundary_crossing", "unclassified_region", "y_par_excluded", "par_requires_ypar_masked",
      "female_y_nonpar", "unsupported_variant", "unsupported_replay", "required_gt_missing",
      "haploid_heterozygous", "unexpected_ploidy", "all_required_reference");
    return priority.indexOf(candidate) < priority.indexOf(current) ? candidate : current;
  }

  static String status(String reason) {
    return reason == null ? "consistent" : reason.equals("mendelian_violation") ? "violation"
      : reason.equals("female_y_nonpar") || reason.equals("unsupported_variant") || reason.equals("unsupported_replay") ? "unsupported" : "not_evaluable";
  }
}
