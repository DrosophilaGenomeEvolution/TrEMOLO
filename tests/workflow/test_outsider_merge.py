"""Run the merge rule's shell block with small BED inputs and real BEDTools."""

import subprocess
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace

from snakemake.utils import format as format_command


ROOT = Path(__file__).resolve().parents[2]


class OutsiderMergeTests(unittest.TestCase):
    def test_deletion_does_not_bridge_insertions_or_mask_other_channels(self):
        rule = (ROOT / "workflow/rules/outsider_te.smk").read_text().split(
            "rule merge_outsider_te_evidence:", 1)[1]
        shell = rule.split('shell:', 1)[1].split('"""')[1]
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            inputs = SimpleNamespace(chromosome_filter=ROOT / "lib/python/workflow/chromosome_filter.py")
            rows = {
                "sniffles": [(100, 101, "sniffles.INS.1"), (110, 1200, "Sniffles2.DEL.2"),
                             (900, 901, "Sniffles2.INS.3")],
                "direct": [(900, 901, "TrEMOLO.INS.4"), (300, 301, "TrEMOLO.INS.5")],
                "soft": [(500, 501, "SOFT.6")],
                "hard": [(700, 701, "HARD.7")],
            }
            for channel, calls in rows.items():
                path = root / channel
                path.write_text("".join(f"chr1\t{start}\t{end}\troo|{identifier}\t1\t+\n"
                                        for start, end, identifier in calls))
                setattr(inputs, channel, path)
            names = ("sniffles_cluster direct_cluster direct_ids direct_only soft_cluster soft_ids "
                     "soft_only hard_cluster hard_ids hard_only merged merged_copy counts positions")
            outputs = SimpleNamespace(**{name: root / name for name in names.split()})
            command = format_command(shell, input=inputs, output=outputs,
                                     params=SimpleNamespace(cluster_distance=100, match_window=30, chrom="."),
                                     WORKDIR=root, OUTSIDER_MERGE_DIR=root, log=root / "merge.log",
                                     WORKFLOW_LOG_HELPER=ROOT / "lib/bash/workflow_logging.sh")
            subprocess.run(["bash", "-c", command], check=True, capture_output=True)
            ids = [line.split("\t")[3] for line in outputs.merged.read_text().splitlines()]
            self.assertCountEqual(ids, ["roo|" + identifier for calls in rows.values()
                                        for _, _, identifier in calls if identifier != "TrEMOLO.INS.4"])
