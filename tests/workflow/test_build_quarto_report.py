#!/usr/bin/env python3

import json
import shlex
import sys
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch


ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "lib/python/workflow"))
from build_quarto_report import (  # noqa: E402
    build_resident_te_data,
    build_report_data,
    normalize_event_type,
    proximity_groups,
    read_ambiguous_call_candidates,
    read_te_infos,
    read_benchmarks,
    read_integration_audit,
    render_source,
    parse_args,
)


HEADER = (
    "#chrom\tstart\tend\tTE|ID\tstrand\tTSD\tpident\tpsize_TE\tSIZE_TE\t"
    "NEW_POS\tFREQ\tFREQ_WITH_CLIPPED\tSV_SIZE\tID_TrEMOLO\tTYPE\n"
)


class BuildQuartoReportTests(unittest.TestCase):
    def test_event_class_keeps_deletions_and_deletion_context_distinct(self):
        examples = {
            "DEL": "deletion", "<DEL>": "deletion", "DEL_DEL": "deletion",
            "DELETION": "deletion", "Repeat_contraction": "deletion",
            "Tandem_contraction": "deletion", "INS_DEL": "insertion",
            "SOFT_DEL": "insertion", "Tandem_expansion": "insertion",
            "UNDEFINED_DEL": "other",
        }
        for event_type, expected in examples.items():
            with self.subTest(event_type=event_type):
                self.assertEqual(normalize_event_type(event_type), expected)

    def test_call_alignment_summary_preserves_mixed_query_statuses_and_unknowns(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            infos, index, manifest, mapping, vcf = self.fixture(root)
            origins = self.write(root, "provenance.tsv",
                "query_id\tevent_id\tread_id\tsequence_origin\tgenomic_alignment_flag\tgenomic_alignment_status\n"
                "q1\tout.1\tsame-read\tread_sequence\t0\tprimary\n"
                "q2\tout.1\tsame-read\tread_sequence\t256\tsecondary\n"
                "q3\tout.1\tsame-read\tread_sequence\t2048\tsupplementary\n"
                "q4\tout.1\t.\tvcf_reported\t.\tnot_applicable\n"
                "ignored\tunreported\tr\tread_sequence\t0\tprimary\n")
            args = dict(te_infos=infos, genome_index=index, manifest_path=manifest,
                        mapping_stats_path=mapping, sv_vcf_path=vcf,
                        enabled_sources=["INSIDER", "OUTSIDER"], title="test",
                        author="", work_directory=str(root), locus_window=100)
            before = build_report_data(**args)
            after = build_report_data(**args, sequence_provenance_paths=[origins])
            self.assertEqual(after['calls'][0]['genomic_alignment_counts'],
                             {'not_applicable': 1, 'primary': 1, 'secondary': 1, 'supplementary': 1})
            self.assertEqual(after['calls'][1]['genomic_alignment_counts'], {})
            self.assertEqual(after['calls'][2]['genomic_alignment_counts'], {})
            for old, new in zip(before['calls'], after['calls']):
                self.assertEqual({k: v for k, v in old.items() if k != 'genomic_alignment_counts'},
                                 {k: v for k, v in new.items() if k != 'genomic_alignment_counts'})
            self.assertEqual(before['summary'], after['summary'])

    def test_workflow_author_argument_accepts_empty_and_named_authors(self):
        from snakemake.utils import format as format_command
        # Exercise the actual rule's shell argument: quoting an empty string
        # with Snakemake previously left a bare --author before the next option.
        author_line = next(line.strip().rstrip("\\").strip()
                           for line in (ROOT / "workflow/rules/report.smk").read_text().splitlines()
                           if line.strip().startswith("--author"))
        required = ["build_quarto_report.py"]
        for name in ("te-infos", "genome-index", "input-manifest", "template", "style",
                     "script", "output-qmd", "output-json"):
            required.extend(["--" + name, "placeholder"])
        with patch.object(sys, "argv", required):
            self.assertEqual(parse_args().author, "")
        for author in ("", "Alice", "Alice et Bob", "O'Brien", "--Auteur"):
            with self.subTest(author=author):
                argument = format_command(author_line, params=SimpleNamespace(author=author))
                with patch.object(sys, "argv", required + shlex.split(argument) + ["--work-directory", "output"]):
                    self.assertEqual(parse_args().author, author)

    def test_integration_summary_distinguishes_exclusions_and_partial_reconstruction(self):
        with tempfile.TemporaryDirectory() as directory:
            path = self.write(Path(directory), 'audit.tsv', 'event_id\tstatus\treason\n'
                              'one\tintegrated\tintegrated\n'
                              'two\trejected\tmissing_observed_sequence\n'
                              'deletion\texcluded\tnon_insertion_event\n')
            summary = read_integration_audit(path)
            self.assertEqual((summary['expected_insertions'], summary['integrated'], summary['rejected'], summary['excluded']), (2, 1, 1, 1))
            self.assertFalse(summary['complete'])
            self.assertEqual(summary['rejections'], [{'event_id': 'two', 'reason': 'missing_observed_sequence'}])
            path.write_text('event_id\tstatus\treason\n')
            self.assertTrue(read_integration_audit(path)['complete'])
            self.assertFalse(read_integration_audit(None)['available'])

    def write(self, root, name, content):
        path = root / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(content)
        return path

    def fixture(self, root):
        te_infos = self.write(
            root,
            "TE_INFOS.bed",
            HEADER
            + "chr1\t100\t101\troo|out.1\t+\tATAT\t99\t98\t20\t100\t40\t50\t22\tTE_ID_OUTSIDER.1.INS.1\tINS\n"
            + "chr1\t180\t181\tcopia|in.1\t-\tNONE\t97\t96\t19\t180\tINSIDER\t25\t21\tTE_ID_INSIDER.2.INSERTION\tINSERTION\n"
            + "chr1\t250\t251\tblood|out.2\t+\tNONE\t95\t94\t18\t250\tNONE\tNONE\t20\tTE_ID_OUTSIDER.3.HARD.1\tHARD\n",
        )
        index = self.write(root, "genome.fasta.fai", "chr1\t1000\t6\t80\t81\n")
        manifest = self.write(
            root,
            "input_manifest.json",
            json.dumps({"inputs": {"genome": {"path": "genome.fa", "sha256": "abc"}}}),
        )
        mapping = self.write(
            root,
            "stats.txt",
            "raw total sequences:\t10\nreads mapped:\t9\nerror rate:\t1.2e-02\n",
        )
        vcf = self.write(
            root,
            "SV.vcf",
            "##fileformat=VCFv4.1\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
            "chr1\t100\t1\tN\t<INS>\t.\tPASS\tSVTYPE=INS;END=100\n"
            "chr1\t200\t2\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=220\n",
        )
        return te_infos, index, manifest, mapping, vcf

    def test_benchmark_durations_units_repeats_and_branch(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            paths = [self.write(root, "outsider_blast_alignment_insertions.tsv", "s\th:m:s\n120.5\t0:02:00\n60\t0:01:00\n"),
                     self.write(root, "insider_minimap2.tsv", "s\th:m:s\n2\t0:00:02\n")]
            timings = read_benchmarks(paths)
            self.assertEqual(timings["sum_job_seconds"], 182.5)
            self.assertEqual([row["seconds"] for row in timings["steps"]], [120.5, 60, 2])
            self.assertEqual(timings["steps"][1]["measurement"], 2)
            self.assertEqual(timings["steps"][2]["branch"], "INSIDER")
            self.assertFalse(read_benchmarks([])["available"])

    def test_invalid_benchmark_fails(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            for content in ("s\nnan\n", "s\n-1\n", "wrong\n2\n", "s\n"):
                path = self.write(root, "invalid.tsv", content)
                with self.assertRaises(ValueError):
                    read_benchmarks([path])

    def test_builds_scientific_summaries_without_changing_calls(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            paths = self.fixture(root)
            data = build_report_data(
                te_infos=paths[0],
                genome_index=paths[1],
                manifest_path=paths[2],
                mapping_stats_path=paths[3],
                sv_vcf_path=paths[4],
                enabled_sources=["INSIDER", "OUTSIDER"],
                title="Example",
                author="Tester",
                work_directory="work",
                locus_window=100,
            )

            self.assertEqual(data["summary"]["calls"], 3)
            self.assertEqual(data["summary"]["families"], 3)
            self.assertEqual(data["summary"]["sources"], {"INSIDER": 1, "OUTSIDER": 2})
            self.assertEqual(data["summary"]["tsd_confirmed"], 1)
            self.assertEqual(data["summary"]["frequency_available"], 2)
            self.assertEqual([call["display_frequency"] for call in data["calls"]], [50, 25, None])
            self.assertEqual(data["mapping_stats"]["reads mapped"], 9)
            self.assertEqual(data["sv_counts"], {"DEL": 1, "INS": 1})
            self.assertEqual(len(data["proximity_groups"]), 1)
            self.assertEqual(data["proximity_groups"][0]["families"], ["copia", "roo"])

    def test_proximity_grouping_does_not_single_linkage_chain(self):
        calls = [
            {"row": 1, "chrom": "chr1", "anchor": 100, "family": "A", "source": "OUTSIDER", "event_id": "a"},
            {"row": 2, "chrom": "chr1", "anchor": 180, "family": "B", "source": "OUTSIDER", "event_id": "b"},
            {"row": 3, "chrom": "chr1", "anchor": 250, "family": "C", "source": "OUTSIDER", "event_id": "c"},
        ]
        groups = proximity_groups(calls, 100)
        self.assertEqual(len(groups), 1)
        self.assertEqual(groups[0]["event_ids"], ["a", "b"])
        self.assertEqual(groups[0]["span"], 80)

    def test_header_only_input_has_a_valid_zero_result(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            path = root / "TE_INFOS.bed"
            path.write_text(HEADER)
            self.assertEqual(read_te_infos(path), [])
            index = self.write(root, "genome.fasta.fai", "chr1\t1000\t6\t80\t81\n")
            manifest = self.write(root, "input_manifest.json", "{}\n")
            data = build_report_data(
                te_infos=path,
                genome_index=index,
                manifest_path=manifest,
                mapping_stats_path=None,
                sv_vcf_path=None,
                enabled_sources=[],
                title="Empty",
                author="",
                work_directory="work",
                locus_window=100,
            )
            self.assertEqual(data["summary"]["calls"], 0)
            self.assertEqual(data["summary"]["families"], 0)
            self.assertEqual(data["calls"], [])
            self.assertEqual(data["proximity_groups"], [])

    def test_rejects_malformed_rows(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "TE_INFOS.bed"
            path.write_text(HEADER + "chr1\tbad\t101\troo|id\t+\tNONE\t1\t2\t3\t4\t5\t6\t7\tid\tINS\n")
            with self.assertRaisesRegex(ValueError, "non-integer coordinates"):
                read_te_infos(path)

    def test_embeds_data_css_and_javascript_in_quarto_source(self):
        template = (
            "title: %%TREMOLO_REPORT_TITLE%%\n"
            "author: %%TREMOLO_REPORT_AUTHOR%%\n"
            "<!-- TREMOLO_REPORT_STYLE -->\n"
            "<!-- TREMOLO_REPORT_DATA -->\n"
            "<!-- TREMOLO_REPORT_SCRIPT -->\n"
        )
        data = {"report": {"title": 'A "title"', "author": "A <B>"}, "calls": []}
        source = render_source(template, "body {}", "console.log('ok')", data)
        self.assertIn('title: "A \\"title\\""', source)
        self.assertIn('author: "A <B>"', source)
        self.assertIn("<style>\nbody {}\n</style>", source)
        self.assertIn("console.log('ok')", source)
        self.assertIn('"author":"A \\u003cB>"', source)

    def test_projects_resident_copies_and_preserves_alternative_assignments(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            copies = self.write(
                root,
                "ALL_TE_COPIES.tsv",
                "copy_id\ttarget\tchrom\tstart\tend\tstrand\tprimary_te\tte_candidates\t"
                "consensus_coverage\tidentity\taligned_bp\tfragment_count\tcandidate_count\tstatus\tstructure\n"
                "TC1\tGENOME\tchr1\t10\t110\t+\troo\tcopia;roo\t85\t91\t100\t2\t2\tfull_length\tambiguous\n"
                "TC2\tGENOME\tchr1\t200\t260\t-\tblood\tblood\t12\t70\t60\t1\t1\tdegraded_relic\tsingle\n",
            )
            matches = self.write(
                root,
                "ALL_TE_MATCHES.tsv",
                "match_id\tcopy_id\ttarget\tchrom\tstart\tend\tstrand\tte_name\tconsensus_length\t"
                "consensus_covered_bp\tconsensus_coverage\tidentity\tbitscore\tbest_evalue\tfragment_count\ttier\tassignment\n"
                "TM1\tTC1\tGENOME\tchr1\t10\t110\t+\troo\t100\t85\t85\t91\t200\t1e-20\t2\tfull_length\tprimary\n"
                "TM2\tTC1\tGENOME\tchr1\t12\t108\t+\tcopia\t120\t80\t66.7\t88\t180\t1e-18\t1\tpartial\talternative\n"
                "TM3\tTC2\tGENOME\tchr1\t200\t260\t-\tblood\t500\t60\t12\t70\t80\t1e-10\t1\tdegraded_relic\tprimary\n",
            )
            fragments = self.write(
                root,
                "ALL_TE_FRAGMENTS.tsv",
                "fragment_id\ttarget\tchrom\tstart\tend\tstrand\tte_name\tconsensus_start\tconsensus_end\t"
                "consensus_length\taligned_bp\tidentity\tmismatches\tgap_opens\tevalue\tbitscore\tfilter_status\tfilter_reason\tredundant_with\tmatch_id\n"
                "TF1\tGENOME\tchr1\t10\t110\t+\troo\t0\t100\t100\t100\t91\t9\t0\t1e-20\t200\taccepted\t.\t.\tTM1\n"
                "TF2\tGENOME\tchr1\t300\t350\t+\troo\t0\t50\t100\t50\t50\t25\t0\t1\t10\trejected\tidentity\t.\t.\n",
            )
            relations = self.write(
                root,
                "ALL_TE_RELATIONS.tsv",
                "relation_id\ttarget\tsource_copy_id\ttarget_copy_id\trelation\toverlap_bp\tconfidence\n"
                "TR1\tGENOME\tTC1\tTC2\tnested_candidate\t10\tprovisional\n",
            )
            value = build_resident_te_data(
                [copies], [matches], [fragments], [relations],
                {"full_length_coverage": 80, "high_confidence_pident": 80},
            )
            self.assertTrue(value["available"])
            self.assertEqual(value["summary"]["copies"], 2)
            self.assertEqual(value["summary"]["ambiguous_copies"], 1)
            self.assertEqual(value["summary"]["multi_te_copies"], 1)
            self.assertEqual(value["summary"]["tiers"], {"degraded_relic": 1, "full_length": 1})
            self.assertEqual(value["summary"]["fragment_status"], {"accepted": 1, "rejected:identity": 1})
            self.assertEqual(value["summary"]["relation_types"], {"nested_candidate": 1})
            self.assertEqual(value["relations"][0]["source_copy_id"], "TC1")
            self.assertEqual(value["relations"][0]["target_copy_id"], "TC2")
            self.assertEqual(value["relations"][0]["relation"], "nested_candidate")
            self.assertEqual(value["copies"][0]["te_candidates"], ["copia", "roo"])
            self.assertEqual(
                [candidate["assignment"] for candidate in value["copies"][0]["candidates"]],
                ["primary", "alternative"],
            )

    def test_resident_catalog_is_explicitly_unavailable_without_inputs(self):
        value = build_resident_te_data(thresholds={"min_pident": 65})
        self.assertFalse(value["available"])
        self.assertEqual(value["copies"], [])
        self.assertEqual(value["thresholds"], {"min_pident": 65})

    def test_projects_only_normalized_ambiguous_call_candidates(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            path = self.write(
                root,
                "TE_CALL_CANDIDATES.tsv",
                "candidate_group_id\tsource\tchrom\tstart\tend\tevent_id\ttremolo_id\tevent_type\t"
                "reported_te\tcandidate_te\tassignment\tcandidate_rank\tcandidate_count\tevidence_count\t"
                "evidence_fraction\tevidence_channels\tambiguity_type\n"
                "TCA1\tOUTSIDER\tchr1\t10\t11\te1\tid1\tINS\troo\troo\treported_primary\t1\t2\t3\t0.75\tdirect\tunresolved_family_candidates\n"
                "TCA1\tOUTSIDER\tchr1\t10\t11\te1\tid1\tINS\troo\tcopia\talternative\t2\t2\t1\t0.25\tdirect\tunresolved_family_candidates\n",
            )
            value = read_ambiguous_call_candidates(path)
            self.assertTrue(value["available"])
            self.assertEqual(value["summary"]["ambiguous_calls"], 1)
            self.assertEqual(value["summary"]["candidate_rows"], 2)
            self.assertEqual(value["summary"]["sources"], {"OUTSIDER": 1})
            self.assertEqual(value["candidates"][1]["candidate_te"], "copia")
            self.assertEqual(value["candidates"][1]["evidence_channels"], ["direct"])


if __name__ == "__main__":
    unittest.main()
