import gzip
import subprocess
import tempfile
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


if __name__ == "__main__":
    unittest.main()
