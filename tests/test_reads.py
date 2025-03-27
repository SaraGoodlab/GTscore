import csv
import gzip
import hashlib
import os
import signal
import subprocess
import tempfile
import time
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]


def fastq(sequence, barcode=None):
    header = "@instrument:1:flowcell:1:1:10:10"
    if barcode is not None:
        header += f" 1:N:0:{barcode}"
    return f"{header}\n{sequence}\n+\n{'I' * len(sequence)}\n"


class ReadTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.directory = Path(self.temp.name)
        self.output = self.directory / "outputs with spaces"
        self.output.mkdir()

    def write(self, filename, text):
        (self.directory / filename).write_text(text)

    def run_perl(self, filename, *args, env=None):
        return subprocess.run(
            ["perl", ROOT / filename, *args, "--outDir", self.output],
            cwd=self.directory, capture_output=True, text=True, env=env,
        )

    def demultiplex(self, filename):
        self.write("barcodes.tsv", "Sample\ti7\ti5\nsample\tAAAA\tCCCC\n")
        return self.run_perl("DemultiplexGTseq.pl", "-b", "barcodes.tsv", "-s", filename)

    def test_demultiplexer_gzip_members_and_barcode_counts(self):
        retained = fastq("AACCGG", "AAAA+CCCC")
        discarded = fastq("AACCAA", "GGGG+TTTT")
        (self.directory / "reads.fastq.gz").write_bytes(
            gzip.compress(retained.encode()) + gzip.compress(discarded.encode())
        )
        result = self.demultiplex("reads.fastq.gz")
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual((self.output / "sample.fastq").read_text(), retained)
        self.assertEqual((self.output / "reads_discarded.fastq").read_text(), discarded)
        summary = (self.output / "reads_DemultiplexGTseq_log.txt").read_text()
        self.assertIn("Retained Reads: 1\nDiscarded Reads: 1", summary)
        self.assertIn("sample\tAAAA+CCCC\t1\n", summary)
        self.assertEqual(
            (self.output / "reads_discardedSummary.txt").read_text(),
            "Barcode\tSequenceCount\nGGGG+TTTT\t1\n",
        )

    def test_demultiplexer_malformed_fastq_publishes_no_output(self):
        self.write("reads.fastq", fastq("AACCGG", "AAAA+CCCC") + "@bad\nAAA\n")
        result = self.demultiplex("reads.fastq")
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("FASTQ record 2", result.stderr)
        self.assertEqual(list(self.output.iterdir()), [])

    def test_demultiplexer_corrupt_gzip_publishes_no_output(self):
        data = gzip.compress(fastq("AACCGG", "AAAA+CCCC").encode())
        (self.directory / "reads.fastq.gz").write_bytes(data[:-5])
        result = self.demultiplex("reads.fastq.gz")
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("Cannot decompress", result.stderr)
        self.assertEqual(list(self.output.iterdir()), [])

    def test_demultiplexer_preserves_existing_run(self):
        self.write("first.fq", fastq("AACCGG", "AAAA+CCCC"))
        self.write("second.fq", fastq("AATCGG", "AAAA+CCCC"))
        first = self.demultiplex("first.fq")
        self.assertEqual(first.returncode, 0, first.stderr)
        files = {p.name: p.read_bytes() for p in self.output.iterdir()}
        second = self.demultiplex("second.fq")
        self.assertNotEqual(second.returncode, 0)
        self.assertEqual(files, {p.name: p.read_bytes() for p in self.output.iterdir()})


    def count(self, panel, samples, *args, env=None):
        self.write(
            "panel.tsv",
            "Locus\tPloidy\tSNPpos\tAllele1\tAllele2\tProbe1\tProbe2\tPrimer\n" + panel,
        )
        self.write("samples.tsv", samples)
        return self.run_perl("AmpliconReadCounter.pl", "-p", "panel.tsv", "--files", "samples.tsv", *args, env=env)

    def table(self, name):
        return [line.split("\t") for line in (self.output / name).read_text().splitlines()]

    def test_counter_keeps_dotted_sample_ids_and_counts_gzip_members(self):
        a = fastq("AAAACCCCCC")
        c = fastq("AAAACCCCCG")
        (self.directory / "s.a.fastq.gz").write_bytes(gzip.compress(a.encode()) + gzip.compress(c.encode()))
        (self.directory / "s.b.fastq.gz").write_bytes(gzip.compress(c.encode()))
        panel = "L1\t2\t1\tA\tC\tCCCCCC\tCCCCCG\tAAAA\n"
        result = self.count(panel, "s.a.fastq.gz\ns.b.fastq.gz\n")
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(self.table("AlleleReads_singleSNPs.txt"), [["", "s.a", "s.b"], ["L1_1", "1,1", "0,1"]])

    def test_counter_transposes_multiple_spooled_locus_blocks(self):
        def primer(i):
            return "GGGG" + "".join("ACGT"[(i // (4 ** n)) % 4] for n in (3, 2, 1, 0))

        panel = "".join(f"L{i}\t2\t1\tA\tC\tCCCCCC\tCCCCCG\t{primer(i)}\n" for i in range(130))
        self.write("first.fq", fastq(primer(0) + "TCCCCCC"))
        self.write("last.fq", fastq(primer(129) + "TCCCCCG"))
        result = self.count(panel, "first.fq\nlast.fq\n")
        self.assertEqual(result.returncode, 0, result.stderr)
        snps = self.table("AlleleReads_singleSNPs.txt")
        haplotypes = self.table("AlleleReads_haplotypes.txt")
        self.assertEqual((len(snps), len(haplotypes)), (131, 131))
        self.assertEqual(snps[1], ["L0_1", "1,0", "0,0"])
        self.assertEqual(snps[-1], ["L129_1", "0,0", "0,1"])
        self.assertEqual(haplotypes[-1], ["L129", "0,0", "0,1"])

    def test_counter_merges_repeated_reads_and_sorted_details_across_batches(self):
        panel = "L1\t2\t1\tA\tC\tCCCCCC\tCCCCCG\tAAAA\n"
        matched_a = "AAAACCCCCC"
        matched_c = "AAAACCCCCG"
        ambiguous = "AAAACCCCCCTCCCCCG"
        primer_only = "AAAATATATA"
        off_target = "TTTTACACAC"
        sequences = [matched_c, off_target, matched_a.lower(), ambiguous, primer_only] * 9
        sequences += [matched_a, primer_only]
        records = [fastq(seq).encode() for seq in sequences]
        (self.directory / "sample.fq.gz").write_bytes(
            gzip.compress(b"".join(records[:19])) + gzip.compress(b"".join(records[19:]))
        )
        for prefix, options in [
            ("whole_", ("--printMatched", "--printDiscarded")),
            ("batched_", ("--batchSize", "1", "--printMatched", "--printDiscarded")),
            ("tables_", ("--batchSize", "2")),
        ]:
            result = self.count(panel, "sample.fq.gz\n", "--i", "fastqgz", "--prefix", prefix, *options)
            self.assertEqual(result.returncode, 0, result.stderr)

        whole = {p.name.removeprefix("whole_"): p.read_bytes() for p in self.output.glob("whole_*")}
        batched = {p.name.removeprefix("batched_"): p.read_bytes() for p in self.output.glob("batched_*")}
        tables = {p.name.removeprefix("tables_"): p.read_bytes() for p in self.output.glob("tables_*")}
        self.assertEqual(batched, whole)
        self.assertEqual(len(tables), 6)
        self.assertEqual(tables, {name: whole[name] for name in tables})
        self.assertEqual(self.table("batched_AlleleReads_singleSNPs.txt")[1], ["L1_1", "10,9"])
        self.assertEqual(self.table("batched_AlleleReads_haplotypes.txt")[1], ["L1", "10,9"])
        self.assertEqual(self.table("batched_sample_matchedReads.txt"), [
            ["Sequence", "Count"], [matched_a, "10"], [matched_c, "9"],
        ])
        self.assertEqual(self.table("batched_sample_unmatchedReads.txt"), [
            ["Sequence", "Count"], [primer_only, "10"], [off_target, "9"],
        ])
        self.assertEqual(self.table("batched_sample_ambiguousReads.txt"), [
            ["Sequence", "Count"], [ambiguous, "9"],
        ])
        self.assertEqual(self.table("batched_GTscore_locusSummary.txt")[1], ["L1", "38", "19", "0.50", "9"])

    def test_counter_checks_haplotype_size_before_enumeration(self):
        panel = "".join(f"L1\t2\t{i}\tA\tC\tCCCCCC\tCCCCCG\tAAAA\n" for i in range(1, 10))
        self.write("s.fq", "")
        result = self.count(panel, "s.fq\n")
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("Locus L1 has 9 SNPs, exceeding the haplotype limit of 8", result.stderr)
        self.assertEqual(list(self.output.iterdir()), [])
        override = self.count(panel, "s.fq\n", "--max-haplotype-snps", "9")
        self.assertEqual(override.returncode, 0, override.stderr)
        self.assertEqual(len(self.table("LocusTable_haplotypes.txt")[1][2].split(",")), 512)

    def test_counter_rejects_nonpositive_batch_size(self):
        panel = "L1\t2\t1\tA\tC\tCCCCCC\tCCCCCG\tAAAA\n"
        self.write("s.fq", fastq("AAAACCCCCC"))
        result = self.count(panel, "s.fq\n", "--batchSize", "0")
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("positive integer", result.stderr)
        self.assertEqual(list(self.output.iterdir()), [])

    def test_counter_parallel_and_resumed_outputs_match_serial(self):
        panel = "L1\t2\t1\tA\tC\tCCCCCC\tCCCCCG\tAAAA\n"
        records = fastq("AAAACCCCCC") * 5 + fastq("AAAACCCCCCTCCCCCG") + fastq("TTTTACACAC")
        (self.directory / "valid.fq.gz").write_bytes(gzip.compress(records.encode()))
        self.write("invalid.fq", "@bad\nAAAA\n")
        self.write("empty.fq", "")
        samples = "Sample\tPath\nz.gzip\tvalid.fq.gz\na.plain\tinvalid.fq\ne.empty\tempty.fq\n"
        options = ("--i", "auto", "--batchSize", "1", "--printMatched", "--printDiscarded")
        cache = self.directory / "count checkpoints"
        checkpoint = ("--checkpointDir", cache)

        failed = self.count(panel, samples, *options, *checkpoint, "--workers", "2", "--retries", "1")
        self.assertNotEqual(failed.returncode, 0)
        self.assertIn("Truncated invalid.fq", failed.stderr)
        self.assertEqual(failed.stderr.count("Retrying a.plain"), 1)
        self.assertEqual(list(self.output.iterdir()), [])
        self.assertEqual(len(list(cache.iterdir())), 2)
        self.assertTrue(all(p.name.startswith("sample-") for p in cache.iterdir()))

        self.write("invalid.fq", fastq("AAAACCCCCG") * 3)
        for prefix, extra_options, hits in [
            ("parallel_", ("--workers", "2"), None),
            ("resumed_", (*checkpoint, "--workers", "2"), 2),
            ("cached_", (*checkpoint, "--batchSize", "10"), 3),
            ("budgeted_", (*checkpoint, "--workers", "3", "--sequenceBudget", "2"), 3),
            ("serial_", (), None),
        ]:
            result = self.count(panel, samples, *options, *extra_options, "--prefix", prefix)
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
            self.assertEqual(result.stderr, "")
            if hits is not None:
                self.assertIn(f"Reused {hits} of 3 sample checkpoints", result.stdout)
            if prefix == "budgeted_":
                self.assertIn("Sequence budget allows 2 workers with batches of up to 1 sequences", result.stdout)

        def outputs(prefix):
            return {p.name.removeprefix(prefix): p.read_bytes() for p in self.output.glob(prefix + "*")}

        serial = outputs("serial_")
        self.assertEqual(len(serial), 15)
        for prefix in ("parallel_", "resumed_", "cached_", "budgeted_"):
            self.assertEqual(outputs(prefix), serial)
        self.assertEqual(self.table("resumed_AlleleReads_singleSNPs.txt"), [
            ["", "z.gzip", "a.plain", "e.empty"], ["L1_1", "5,0", "0,3", "0,0"],
        ])

        reordered = "Sample\tPath\na.plain\tinvalid.fq\nz.gzip\tvalid.fq.gz\ne.empty\tempty.fq\n"
        result = self.count(panel, reordered, *options, *checkpoint, "--prefix", "reordered_")
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("Reused 3 of 3 sample checkpoints", result.stdout)
        self.assertEqual(self.table("reordered_AlleleReads_singleSNPs.txt"), [
            ["", "a.plain", "z.gzip", "e.empty"], ["L1_1", "0,3", "5,0", "0,0"],
        ])

    def test_counter_checkpoint_fingerprints_fastq_panel_and_settings(self):
        panel = "L1\t2\t1\tC\tA\tCCCCCG\tCCCCCC\tAAAA\n"
        cache = self.directory / "checkpoints"
        samples = "s.fq\n"
        self.write("s.fq", fastq("AAAACCCCCC"))
        path = self.directory / "s.fq"

        def cached_counts(prefix, hits, counts, current_panel=panel, options=()):
            result = self.count(current_panel, samples, "--checkpointDir", cache,
                                "--prefix", prefix, *options)
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
            self.assertIn(f"Reused {hits} of 1 sample checkpoints", result.stdout)
            self.assertEqual(self.table(prefix + "AlleleReads_singleSNPs.txt")[1], ["L1_1", counts])

        cached_counts("first_", 0, "1,0")
        stamp = path.stat()
        self.write("s.fq", fastq("AAAACCCCCG"))
        os.utime(path, ns=(stamp.st_atime_ns, stamp.st_mtime_ns))
        cached_counts("new_reads_", 0, "0,1")
        cached_counts("new_order_", 0, "1,0", options=("--alleleOrder", "original"))
        cached_counts("new_panel_", 0, "1,0", current_panel="L1\t2\t1\tA\tC\tCCCCCG\tCCCCCC\tAAAA\n")
        cached_counts("reused_", 1, "0,1", options=("--i", "auto"))

    @unittest.skipUnless(os.name == "posix", "requires POSIX process signals")
    def test_counter_termination_keeps_completed_checkpoints(self):
        panel = "Locus\tPloidy\tSNPpos\tAllele1\tAllele2\tProbe1\tProbe2\tPrimer\n"
        self.write("panel.tsv", panel + "L1\t2\t1\tA\tC\tCCCCCC\tCCCCCG\tAAAA\n")
        self.write("samples.tsv", "quick.fq\nslow.fq.gz\n")
        self.write("quick.fq", fastq("AAAACCCCCC"))
        slow = self.directory / "slow.fq.gz"
        block = fastq("AAAACCCCCG" + "T" * 140).encode() * 10000
        with gzip.open(slow, "wb", compresslevel=1) as handle:
            for _ in range(200):
                handle.write(block)
        cache = self.directory / "checkpoints"
        arguments = ["-p", "panel.tsv", "--files", "samples.tsv", "--workers", "2",
                     "--i", "auto", "--checkpointDir", cache]
        command = ["perl", ROOT / "AmpliconReadCounter.pl", *arguments, "--outDir", self.output]
        with subprocess.Popen(command, cwd=self.directory, stdout=subprocess.PIPE,
                              stderr=subprocess.PIPE, text=True, start_new_session=True) as run:
            try:
                deadline = time.monotonic() + 10
                while not (list(cache.glob("sample-*")) and list(cache.glob(".partial-*"))):
                    self.assertIsNone(run.poll())
                    self.assertLess(time.monotonic(), deadline, "sample checkpoint was never published")
                    time.sleep(0.02)
                run.terminate()
                stdout, stderr = run.communicate(timeout=5)
                self.assertNotEqual(run.returncode, 0)
                self.assertIn("Counting interrupted by SIGTERM", stderr, stdout + stderr)
            finally:
                if run.returncode is None:
                    os.killpg(run.pid, signal.SIGKILL)
                    run.communicate()

        self.assertEqual(list(self.output.iterdir()), [])
        self.assertEqual(len(list(cache.glob("sample-*"))), 1)
        slow.write_bytes(gzip.compress(fastq("AAAACCCCCG").encode()))
        result = self.run_perl("AmpliconReadCounter.pl", *arguments)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertIn("Reused 1 of 2 sample checkpoints", result.stdout)
        self.assertEqual(self.table("AlleleReads_singleSNPs.txt")[1], ["L1_1", "1,0", "0,1"])

    def test_counter_rejects_damaged_checkpoint(self):
        panel = "L1\t2\t1\tA\tC\tCCCCCC\tCCCCCG\tAAAA\n"
        self.write("s.fq", fastq("AAAACCCCCC"))
        cache = self.directory / "checkpoints"
        result = self.count(panel, "s.fq\n", "--checkpointDir", cache, "--prefix", "initial_")
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        next(cache.glob("sample-*/counts.json")).write_text("0\n{}\n")
        result = self.count(panel, "s.fq\n", "--checkpointDir", cache, "--prefix", "damaged_")
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("Damaged sample counts", result.stderr)
        self.assertEqual(list(self.output.glob("damaged_*")), [])

    def test_counter_rejects_duplicate_and_truncated_inputs(self):
        panel = "L1\t2\t1\tA\tC\tCCCCCC\tCCCCCG\tAAAA\n"
        self.write("s.fq", fastq("AAAACCCCCC") + "@bad\nAAAA\n")
        result = self.count(panel, "Sample\tPath\nsample\ts.fq\nsample\ts.fq\n")
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("Duplicate sample ID", result.stderr)
        result = self.count(panel, "Sample\tPath\nsample\ts.fq\n", "--batchSize", "1", "--printMatched")
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("Truncated", result.stderr)
        self.assertIn("FASTQ record 2", result.stderr)
        self.assertEqual(list(self.output.iterdir()), [])

    def test_ambiguity_and_partial_haplotypes(self):
        panel = (
            "L1\t2\t1\tA\tC\tCCCCCC\tCCCCCG\tAAAA\n"
            "L1\t2\t2\tG\tT\tTCTCTC\tTCTCTG\tAAAA\n"
        )
        good, partial, ambiguous = ("AAAACCCCCCTCTCTC", "AAAACCCCCC", "AAAACCCCCCTCCCCCG")
        self.write("s.fq", "".join(fastq(seq) for seq in (good, partial, ambiguous)))
        result = self.count(panel, "s.fq\n", "--printDiscarded", "--printMatched")
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(self.table("AlleleReads_singleSNPs.txt")[1:], [["L1_1", "2,0"], ["L1_2", "1,0"]])
        self.assertEqual(self.table("AlleleReads_haplotypes.txt")[1], ["L1", "1,0,0,0"])
        self.assertEqual(self.table("GTscore_individualSummary.txt")[1], ["s", "3", "0", "0", "2", "0.00", "0.00", "0.67", "1", "0.33"])
        self.assertEqual(self.table("s_ambiguousReads.txt"), [["Sequence", "Count"], [ambiguous, "1"]])
        diagnostic = self.run_perl("matchReads.pl", "-p", "panel.tsv", "--files", "samples.tsv")
        self.assertEqual(diagnostic.returncode, 0, diagnostic.stderr)
        self.assertEqual(self.table("matchedReads_primerProbeAligned.txt")[1:], [
            ["s", "L1_1", partial, "1"], ["s", "L1_1", good, "1"], ["s", "L1_2", good, "1"],
        ])

    def test_match_reads_merges_sorted_batches_in_both_modes(self):
        panel = (
            "L1\t2\t1\tA\tC\tCCCCCC\tCCCCCG\tAAAA\n"
            "L10\t2\t2\tA\tC\tTCTCTC\tTCTCTG\tAAAA\n"
        )
        reads = ("AAAACCCCCC", "AAAATCTCTC", "aaaacccccc")
        self.write("s.fq", "".join(fastq(sequence) for sequence in reads) * 20)
        counted = self.count(panel, "s.fq\n")
        self.assertEqual(counted.returncode, 0, counted.stderr)
        for mode in ("primer", "primerProbe"):
            options = ("--panel", "panel.tsv", "--samples", "samples.tsv", "--matchType", mode)
            whole = self.run_perl("matchReads.pl", *options)
            batched = self.run_perl("matchReads.pl", *options, "--batchSize", "1", "--prefix", "batch_")
            self.assertEqual(whole.returncode, 0, whole.stderr)
            self.assertEqual(batched.returncode, 0, batched.stderr)
            name = f"matchedReads_{mode}Aligned.txt"
            self.assertEqual((self.output / name).read_bytes(), (self.output / ("batch_" + name)).read_bytes())
            self.assertIn("40", [row[-1] for row in self.table(name)[1:]])

    def test_shared_primer_reports_matching_locus_deterministically(self):
        panel = (
            "L1\t2\t1\tA\tC\tCCCCCC\tCCCCCG\tAAAA\n"
            "L2\t2\t1\tT\tG\tTCTCTC\tTCTCTG\tAAAAT\n"
        )
        self.write("s.fq", fastq("AAAACTCTCTC"))
        for seed in ("1", "3"):
            result = self.count(panel, "s.fq\n", "--prefix", seed, env={
                **os.environ, "PERL_HASH_SEED": seed, "PERL_PERTURB_KEYS": "2",
            })
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertEqual(self.table(seed + "GTscore_locusSummary.txt")[1:], [
                ["L1", "0", "0", "NA", "0"], ["L2", "1", "1", "1.00", "0"],
            ])

    def test_alternate_probe_rows_count_an_allele_once(self):
        panel = (
            "L1\t2\t1\tA\tC\tCCCCCC\tCCCCCG\tAAAA\n"
            "L1\t2\t1\tA\tC\tCCCCCCTT\tCCCCCGTT\tAAAA\n"
        )
        self.write("s.fq", fastq("AAAACCCCCCTT"))
        result = self.count(panel, "s.fq\n")
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(self.table("AlleleReads_singleSNPs.txt")[1:], [["L1_1", "1,0"]])

    def test_alternate_primers_keep_their_own_probe_sets(self):
        panel = (
            "L1\t2\t1\tA\tC\tCCCCCC\tCCCCCG\tAAAAT\n"
            "L1\t2\t1\tA\tC\tTCTCTC\tTCTCTG\tGGTTG\n"
        )
        self.write(
            "s.fq",
            fastq("AAAATGCCCCCC") + fastq("GGTTGTCTCTG") + fastq("AAAATTCTCTG"),
        )
        result = self.count(panel, "s.fq\n", "--useFullPrimer")
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(self.table("AlleleReads_singleSNPs.txt")[1:], [["L1_1", "1,1"]])
        self.assertEqual(self.table("GTscore_locusSummary.txt")[1], ["L1", "3", "2", "0.67", "0"])

    def test_number_of_reads_is_conserved_when_probe_matches_cross_locus(self):
        locus1 = "L1\t2\t1\tA\tC\tCCCCCC\tCCCCCG\tAAAA\n"
        locus2 = "L2\t2\t1\tG\tT\tCCCCCC\tCCCCCT\tAAAA\n"
        self.write("s.fq", fastq("AAAACCCCCC"))
        result = self.count(locus1 + locus2, "s.fq\n")
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(self.table("AlleleReads_singleSNPs.txt")[1:], [["L1_1", "0,0"], ["L2_1", "0,0"]])
        self.assertEqual(self.table("GTscore_individualSummary.txt")[1][8], "1")


    def test_mismatches_keep_first_row_and_wrapped_reference(self):
        self.write("ref.fasta", ">L1 full label\nAA\nAR\n")
        self.write(
            "matched.tsv",
            "Sample\tLocus\tSequence\tCount\ns\tL1_1\tACAG\t7\ns\tL1_1\tAAA\t2\n",
        )
        result = self.run_perl(
            "seqMismatchPositions.pl", "--amplicons", "ref.fasta", "--matchedSeqs", "matched.tsv",
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(self.table("mismatchPositions_primerProbe.txt"), [
            ["Locus", "RefSeq", "Mismatches"], ["L1_1", "AAAR", "0,7,0,0"],
        ])


    def test_pipeline_from_fastq_to_exports_in_new_run_directory(self):
        self.write(
            "run panel.tsv",
            "Locus\tPloidy\tSNPpos\tAllele1\tAllele2\tProbe1\tProbe2\tPrimer\tCorr1\tCorr2\n"
            "L1\t2\t1\tA\tC\tCCCCCC\tCCCCCG\tAAAA\t0\t0\n",
        )
        inputs = self.directory / "read files"
        inputs.mkdir()
        # A leading backslash is a relative filename on POSIX.
        second_fastq = "\\sample.b.fq" if os.name == "posix" else "sample.b.fq"
        (inputs / "sample.a.fq").write_text(fastq("AAAACCCCCC") * 20 + fastq("AAAACCCCCCTCCCCCG"))
        (inputs / second_fastq).write_text(fastq("AAAACCCCCG") * 20)
        self.write("sample manifest.tsv", f"Sample\tPath\nS-a.1\tsample.a.fq\n002\t{second_fastq}\n")
        self.write(
            "metadata.tsv",
            "sample_type\trepunit\tcollection\tindiv\n"
            "mixture\tNA\tB\t002\nmixture\tNA\tA\tS-a.1\n",
        )
        run_dir = self.output / "run 1"
        cache = self.directory / "count checkpoints"
        command = [
            "Rscript", ROOT / "GTscore_pipeline.R", "--out-dir", run_dir, "--panel", "run panel.tsv",
            "--samples", "sample manifest.tsv", "--in-dir", inputs, "--mode", "both",
            "--batch-size", "1", "--workers", "3", "--sequence-budget", "2", "--checkpoint-dir", cache, "--retries", "1",
            "--correct-reads", "--genepop", "--rubias", "--metadata", "metadata.tsv",
            "--duplicates", "--min-match", "0", "--min-common", "1",
            "--plots", "--qc-report", "--call-diagnostics",
        ]
        result = subprocess.run(command, cwd=self.directory, capture_output=True, text=True,
                                env={**os.environ, "TZ": ""})
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertIn("Reused 0 of 2 sample checkpoints", result.stdout)
        self.assertNotIn("timedatectl", result.stderr)
        self.assertEqual(
            (run_dir / "polyGenResults_singleSNPs.txt").read_text(),
            "\tS-a.1\t002\nL1_1\tA,A\tC,C\n",
        )
        self.assertIn("002,\t0202", (run_dir / "Genepop_singleSNPs.txt").read_text())
        rubias = (run_dir / "Rubias_singleSNPs.tsv").read_text()
        self.assertIn("mixture\tNA\tA\tS-a.1\tA\tA", rubias)
        self.assertIn("mixture\tNA\tB\t002\tC\tC", rubias)
        self.assertIn("p_thresh\t0.05", (run_dir / "run.tsv").read_text())
        self.assertIn("batch_size\t1", (run_dir / "run.tsv").read_text())
        self.assertIn("workers\t3", (run_dir / "run.tsv").read_text())
        self.assertIn("sequence_budget\t2", (run_dir / "run.tsv").read_text())
        self.assertIn(f"checkpoint_dir\t{cache}", (run_dir / "run.tsv").read_text())
        self.assertIn("retries\t1", (run_dir / "run.tsv").read_text())
        with (run_dir / "inputs.tsv").open() as handle:
            fingerprints = {row["path"]: row["sha256"] for row in csv.DictReader(handle, delimiter="\t")}
        for path in (inputs / "sample.a.fq", inputs / second_fastq):
            self.assertEqual(fingerprints[str(path)], hashlib.sha256(path.read_bytes()).hexdigest())
        self.assertFalse((run_dir / "FASTQ_inputDigests.bin").exists())
        self.assertTrue((run_dir / "Genepop_haplotypes.txt").exists())
        self.assertTrue((run_dir / "samplePlots_singleSNPs" / "S-a.1_scatter.jpg").exists())

        html = (run_dir / "QC_report.html").read_text()
        self.assertEqual(html.count('<section class="mode"'), 2)
        self.assertIn("Read assignment", html)
        self.assertIn("4.8%", html)
        self.assertIn("1 pair meets the screening criteria", html)
        self.assertIn("duplicatePairs_haplotypes.tsv", html)
        self.assertIn('data-plot-counts', html)
        self.assertIn("callDiagnostics_singleSNPs.tsv", html)
        self.assertNotIn('<script src=', html)
        for mode in ("singleSNPs", "haplotypes"):
            with (run_dir / f"callDiagnostics_{mode}.tsv").open() as handle:
                rows = list(csv.DictReader(handle, delimiter="\t"))
            self.assertEqual([row["Sample"] for row in rows], ["S-a.1", "002"])
            self.assertEqual([row["ReadDepth"] for row in rows], ["20", "20"])
            self.assertEqual([row["Genotype"] for row in rows], ["A,A", "C,C"])
            self.assertTrue(all(float(row["LogLikelihoodGap"]) > 0 for row in rows))
            self.assertTrue(all(row["NoCallReason"] == "NA" for row in rows))

        replay = self.output / "run 2"
        self.write("legacy read summary.tsv", (
            "Sample\tTotal Reads\tOff-target Reads\tPrimer Only Reads\tPrimer Probe Reads\n"
            "002\t20\t0\t0\t20\n"
        ))
        replay_command = [
            "Rscript", ROOT / "GTscore_pipeline.R", "--out-dir", replay,
            "--locus-table", run_dir / "LocusTable_singleSNPs.txt",
            "--allele-reads", run_dir / "AlleleReads_singleSNPs.txt",
            "--qc-report", "--read-summary", "legacy read summary.tsv",
        ]
        result = subprocess.run(replay_command, cwd=self.directory, capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertEqual(
            (replay / "polyGenResults_singleSNPs.txt").read_bytes(),
            (run_dir / "polyGenResults_singleSNPs.txt").read_bytes(),
        )

        replay_report = (replay / "QC_report.html").read_text()
        self.assertIn("predates the ambiguous-read count", replay_report)
        self.assertIn("Samples missing from the read summary", replay_report)
        self.assertIn("Enable duplicate comparisons", replay_report)
        self.assertFalse((replay / "callDiagnostics_singleSNPs.tsv").exists())

        second = subprocess.run(command, cwd=self.directory, capture_output=True, text=True)
        self.assertNotEqual(second.returncode, 0)
        self.assertIn("Output directory must be new", second.stderr)


    def test_pipeline_rejects_invalid_metadata_and_read_summary_before_counting(self):
        self.write("metadata.tsv", "indiv\nsample\n")
        self.write("read-summary.tsv", (
            "Sample\tTotal Reads\tOff-target Reads\tPrimer Only Reads\tPrimer Probe Reads\n"
            "sample\t-1\t0\t0\t0\n"
        ))
        out = self.output / "invalid auxiliary input"
        command = [
            "Rscript", ROOT / "GTscore_pipeline.R", "--out-dir", out,
            "--panel", "missing-panel.tsv", "--samples", "missing-samples.tsv",
        ]
        for options, message in (
            (["--rubias", "--metadata", "metadata.tsv"], "Sample metadata requires columns"),
            (["--qc-report", "--read-summary", "read-summary.tsv"], "invalid count in Total Reads"),
        ):
            with self.subTest(options=options):
                result = subprocess.run(command + options, cwd=self.directory, capture_output=True, text=True)
                self.assertNotEqual(result.returncode, 0)
                self.assertIn(message, result.stderr)
                self.assertEqual(list(self.output.iterdir()), [])

    def test_count_table_report_escapes_ids_and_reports_no_calls(self):
        locus = 'L<mark>1</mark>'
        sample = 'A&"<img src=x>'
        self.write("loci.tsv", f"Locus_ID\tploidy\talleles\n{locus}\t2\tA,C\n")
        self.write("counts.tsv", f"\t{sample}\n{locus}\t0,0\n")
        run = self.output / "report"
        command = [
            "Rscript", ROOT / "GTscore_pipeline.R", "--out-dir", run,
            "--locus-table", "loci.tsv", "--allele-reads", "counts.tsv",
            "--qc-report", "--call-diagnostics",
        ]
        result = subprocess.run(command, cwd=self.directory, capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        html = (run / "QC_report.html").read_text()
        self.assertIn("L&lt;mark&gt;1&lt;/mark&gt;", html)
        self.assertIn("A&amp;&quot;&lt;img src=x&gt;", html)
        self.assertNotIn("<img src=x>", html)
        self.assertIn("Read assignment is available for FASTQ runs", html)
        with (run / "callDiagnostics_singleSNPs.tsv").open() as handle:
            row, = csv.DictReader(handle, delimiter="\t")
        self.assertEqual(row["Locus_ID"], locus)
        self.assertEqual(row["Sample"], sample)
        self.assertEqual(row["NoCallReason"], "zero_depth")


if __name__ == "__main__":
    unittest.main()
