import csv
import gzip
import json
import sqlite3
import struct
from contextlib import closing

import pytest

from tools.enrich_protein_names import SPOT_CHECKS, format_title, main


@pytest.fixture
def run_enrichment(tmp_path):
    def run(accessions, *, entries="", tree="", pgap="", hits="", tblouts=(), sqlite=None, gzip_out=True):
        meta = tmp_path / "atlas.meta"
        hash_cap = 8
        names = bytearray()
        records = bytearray()
        for accession in accessions:
            name = accession.encode()
            records.extend(struct.pack("<QIHHIIII", 0, len(names), len(name), 300, 0, 0, 0, 0))
            names.extend(name)
        header = struct.pack(
            "<8sIIIIQIIQ16x", b"0PDBv4", len(accessions), len(accessions), 55, 512,
            len(accessions) * 300, 300, hash_cap, len(names),
        )
        meta.write_bytes(header + records + bytes(8 * hash_cap) + names)

        entry_list = tmp_path / "entry.list"
        entry_list.write_text("ENTRY_AC\tENTRY_TYPE\tENTRY_NAME\n" + entries)
        tree_path = tmp_path / "ParentChildTreeFile.txt"
        tree_path.write_text(tree)
        pgap_tsv = tmp_path / "hmm_PGAP.tsv"
        pgap_tsv.write_text(
            "#ncbi_accession\tsource_identifier\tlabel\tsequence_cutoff\tdomain_cutoff\thmm_length\t"
            "family_type\tfor_structural_annotation\tfor_naming\tfor_AMRFinder\t"
            "product_name\tgene_symbol\tgene_synonyms\n" + pgap,
        )
        protein2ipr = tmp_path / "protein2ipr.tsv.gz"
        with gzip.open(protein2ipr, "wt") as handle:
            handle.write(hits)

        output = tmp_path / ("enrichment.tsv.gz" if gzip_out else "enrichment.tsv")
        receipt = tmp_path / "receipt.json"
        args = [
            "--meta", str(meta), "--entry-list", str(entry_list), "--tree", str(tree_path),
            "--pgap-tsv", str(pgap_tsv), "--protein2ipr", str(protein2ipr),
            "--out", str(output), "--receipt", str(receipt),
        ]
        for i, content in enumerate(tblouts):
            path = tmp_path / f"pgap_{i}.tblout"
            path.write_text(content)
            args.extend(("--pgap-tblout", str(path)))
        if sqlite is not None:
            args.extend(("--sqlite", str(sqlite)))
        assert main(args) == 0
        open_result = gzip.open if gzip_out else open
        with open_result(output, "rt", encoding="utf-8") as handle:
            reader = csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE)
            assert reader.fieldnames == ["dom_id", "uniprot", "title", "gene", "aliases", "source"]
            rows = {row["uniprot"]: row for row in reader}
        return rows, json.loads(receipt.read_text())

    return run


def pgap_row(accession, source, label, family_type, title, gene="", synonyms="", for_naming="Y"):
    return "\t".join((
        accession, source, label, "100", "100", "230", family_type,
        "Y", for_naming, "N", title, gene, synonyms,
    )) + "\n"


def test_iscb_prefers_pgap_and_preserves_interpro_aliases(run_enrichment):
    rows, receipt = run_enrichment(
        ["B5W0T1", "NOHITS"],
        entries="IPR047693\tFamily\tRNA-guided endonuclease IscB-like\n"
                "IPR003615\tDomain\tHNH nuclease\nIPR028360\tDomain\tRRXRR domain\n",
        pgap=pgap_row(
            "NF040563.1", "", "guided_IscB", "equivalog", "RNA-guided endonuclease IscB",
            "iscB;iscB2", "ys1,ys2",
        ),
        hits="B5W0T1\tIPR047693\tIscB-like\tNF040563\t1\t314\n"
             "B5W0T1\tIPR003615\tHNH nuclease\tPF01844\t87\t119\n"
             "B5W0T1\tIPR028360\tRRXRR domain\tPF14239\t24\t58\n"
             "NOTINMETA\tIPR047693\tIscB-like\tNF040563\t1\t314\n",
    )
    assert list(rows) == ["B5W0T1"]
    row = rows["B5W0T1"]
    assert (row["dom_id"], row["title"], row["gene"], row["source"]) == (
        "0", "RNA-guided endonuclease IscB", "iscB", "pgap",
    )
    aliases = row["aliases"].split(" | ")
    assert "iscB" not in aliases
    assert aliases[:4] == ["iscB2", "ys1", "ys2", "guided IscB"]
    assert "RNA-guided endonuclease IscB-like" in aliases
    assert "HNH nuclease" in aliases and "RRXRR domain" in aliases
    assert aliases.index("RRXRR domain") < aliases.index("NF040563")
    assert "IPR047693" in aliases
    assert receipt["n_meta_proteins"] == 2
    assert receipt["n_ipr_matched"] == receipt["n_pgap_matched"] == receipt["n_rows_written"] == 1
    assert receipt["n_with_title"] == 1
    assert receipt["n_with_aliases_only"] == receipt["n_tblout_matched"] == 0
    assert receipt["by_source"] == {"pgap": 1}
    assert receipt["by_rank_tier"] == {"2": 1}


def test_family_depth_then_span_with_interleaved_hits(run_enrichment):
    rows, receipt = run_enrichment(
        ["D6XY15", "U2UMQ6"],
        entries="IPR000001\tFamily\tParent family\n"
                "IPR000002\tFamily\tShort-span child family\n"
                "IPR000003\tFamily\tLong-span child family\n"
                "IPR000004\tDomain\tSpecific domain\n"
                "IPR000005\tHomologous_superfamily\tBroad superfamily\n"
                "IPR000006\tFamily\tATPase domain-containing protein\n",
        tree="IPR000001::Parent family::\n--IPR000002::Short-span child family::\n"
             "--IPR000003::Long-span child family::\n----IPR000006::ATPase domain-containing protein::\n",
        hits="D6XY15\tIPR000001\tparent\tPF00001\t1\t300\n"
             "D6XY15\tIPR000003\tlong child\tPF00003\t1\t15\n"
             "U2UMQ6\tIPR000004\tdomain\tPF00004\t5\t210\n"
             "D6XY15\tIPR000002\tshort child\tPF00002\t1\t35\n"
             "D6XY15\tIPR000004\tdomain\tPF00004\t5\t210\n"
             "D6XY15\tIPR000005\tsuperfamily\tPF00005\t1\t300\n"
             "D6XY15\tIPR000006\tdomain contains\tPF00006\t1\t300\n"
             "D6XY15\tIPR000003\tlong child\tPF00003\t1\t70\n",
        gzip_out=False,
    )
    assert rows["D6XY15"]["title"] == "Long-span child family"
    assert rows["D6XY15"]["gene"] == ""
    assert rows["D6XY15"]["aliases"].count("IPR000003") == 1
    assert rows["U2UMQ6"]["title"] == "Specific domain"
    assert rows["U2UMQ6"]["source"] == "interpro_domain"
    assert receipt["by_rank_tier"] == {"4": 1, "6": 1}
    assert receipt["n_ipr_matched"] == 2


def test_non_naming_entries_are_searchable(run_enrichment):
    descriptions = {
        "Family": "Uncharacterized protease family",
        "Domain": "Domain of unknown function (DUF100)",
        "Active_site": "Protease active site",
        "Binding_site": "Metal binding site",
        "Conserved_site": "Conserved site",
        "Repeat": "Leucine-rich repeat",
        "PTM": "Myristoylation site",
        "Homologous_superfamily": "Broad protease superfamily",
    }
    entries = "".join(
        f"IPR{i:06d}\t{kind}\t{description}\n"
        for i, (kind, description) in enumerate(descriptions.items())
    )
    hits = "".join(
        f"P04637\tIPR{i:06d}\t{description}\tPF00001\t1\t20\n"
        for i, description in enumerate(descriptions.values())
    )
    rows, receipt = run_enrichment(
        ["P04637", "A0A838RR12", "A0A0P9E2G0"], entries=entries + "IPR000099\tDomain\tHNH nuclease\n",
        hits=hits + "A0A838RR12\tIPR000000\tunknown\tNF000001\t1\t20\n"
        "A0A838RR12\tIPR000099\tHNH nuclease\tPF00099\t1\t20\n"
        "A0A0P9E2G0\tIPR000900\tUnknown to the entry catalog\tPF00900\t1\t20\n",
        pgap=pgap_row("NF000001.2", "", "bare_label", "superfamily", "UPF0554 protein"),
    )
    row = rows["P04637"]
    assert row["title"] == "" and row["source"] == "interpro"
    assert set(descriptions.values()).issubset(row["aliases"].split(" | "))
    assert rows["A0A838RR12"]["title"] == "HNH nuclease"
    assert rows["A0A0P9E2G0"]["title"] == ""
    assert "Unknown to the entry catalog" in rows["A0A0P9E2G0"]["aliases"]
    assert receipt["n_with_aliases_only"] == 2


def test_pgap_ranks_and_versioned_source_identifier(run_enrichment):
    pgap = (
        pgap_row("NF000001.1", "TIGR01766.8", "top_hit", "exception", "specific exception", "abc,def")
        + pgap_row("NF000002.1", "", "equivalent", "equivalog", "specific equivalog", "ghi")
        + pgap_row("NF000003.1", "", "subgroup", "subfamily", "specific subfamily", "jkl")
        + pgap_row("NF000004.1", "", "generic", "subfamily", "domain-containing protein")
        + pgap_row("NF000005.1", "PF04242.2", "broad_family", "superfamily", "specific superfamily", "mno")
        + pgap_row("NF000006.1", "", "alias_only", "exception", "informative excluded name", for_naming="N")
    )
    results = {
        "X00000": ("NF000002", "NF000003", "TIGR01766.4"),
        "X00001": ("NF000003", "NF000002.3"),
        "X00002": ("NF000004", "NF000003"),
        "X00003": ("PF04242", "NF000006", "NF000004"),
        "X00004": ("PF04242",),
    }
    hits = "".join(
        f"{protein}\t{('IPR000002' if protein == 'X00004' else 'IPR000001')}"
        f"\tInterPro name\t{profile}\t1\t200\n"
        for protein, profiles in results.items() for profile in profiles
    )
    rows, receipt = run_enrichment(
        list(results), pgap=pgap, hits=hits,
        entries="IPR000001\tFamily\tCurated InterPro family\nIPR000002\tDomain\tSpecific domain\n",
    )
    assert [(row["title"], row["gene"], row["source"]) for row in rows.values()] == [
        ("Specific exception", "abc", "pgap"),
        ("Specific equivalog", "ghi", "pgap"),
        ("Specific subfamily", "jkl", "pgap_family"),
        ("Curated InterPro family", "", "interpro"),
        ("Specific superfamily", "", "pgap_family"),
    ]
    assert "Informative excluded name" in rows["X00003"]["aliases"]
    assert "mno" in rows["X00004"]["aliases"].split(" | ")
    assert receipt["by_rank_tier"] == {str(i): 1 for i in range(1, 6)}


def test_tblout_merges_multiple_files_and_rescues_purged_proteins(run_enrichment):
    rows, receipt = run_enrichment(
        ["A0A838RR12", "A0A0P9E2G0", "B5W0T1", "Q99ZW2"],
        pgap=(
            pgap_row("NF040563.1", "", "guided_IscB", "equivalog", "RNA-guided endonuclease IscB", "iscB")
            + pgap_row("NF040564.2", "TIGR01766.2", "other", "equivalog", "Another endonuclease")
        ),
        entries="IPR047693\tFamily\tRNA-guided endonuclease IscB-like\n",
        hits="B5W0T1\tIPR047693\tIscB-like\tPF01844\t1\t300\n",
        tblouts=(
            "# target accession query accession E-value score bias ...\n"
            "A0A838RR12 - guided_IscB NF040563.1 3.2e-60 250.7 0.2 remaining fields\n"
            "B5W0T1 - guided_IscB NF040563.1 7e-33 125 0.0 remaining fields\n"
            "Q99ZW2 - unmatched PF00001.1 1e-50 100 0.0 remaining fields\n",
            "uniprot\thmm_acc\tevalue\tscore\n"
            "A0A838RR12\tNF040564.2\t1e-55\t225.0\n"
            "A0A0P9E2G0\tTIGR01766\t4e-45\t200.3\n",
        ),
    )
    assert rows["A0A838RR12"]["title"] == "RNA-guided endonuclease IscB"
    assert rows["A0A838RR12"]["gene"] == "iscB"
    assert rows["A0A0P9E2G0"]["title"] == "Another endonuclease"
    assert "RNA-guided endonuclease IscB-like" in rows["B5W0T1"]["aliases"]
    assert "Q99ZW2" not in rows
    assert receipt["n_ipr_matched"] == 1
    assert receipt["n_pgap_matched"] == receipt["n_tblout_matched"] == 3
    assert receipt["by_source"] == {"pgap": 3}


def test_alias_cap_keeps_whole_names_before_accessions(run_enrichment):
    names = [f"Distinct {i} " + "long annotation " * 3 + "family" for i in range(8)]
    rows, _ = run_enrichment(
        ["U2UMQ6"],
        entries="".join(f"IPR{i:06d}\tFamily\t{name}\n" for i, name in enumerate(names)),
        hits="".join(
            f"U2UMQ6\tIPR{i:06d}\tfamily\tPF{i:05d}\t1\t100\n" for i in range(len(names))
        ),
    )
    row = rows["U2UMQ6"]
    aliases = row["aliases"].split(" | ")
    assert row["title"] == names[0]
    assert len(row["aliases"]) <= 350
    assert aliases[:5] == names[1:6]
    assert all(alias in names or alias.startswith(("IPR", "PF")) for alias in aliases)


def test_readonly_receipt_audit(tmp_path, run_enrichment):
    path = tmp_path / "protein metadata.sqlite"
    with closing(sqlite3.connect(path)) as connection, connection:
        connection.execute("CREATE TABLE proteins(dom_id INTEGER PRIMARY KEY, title TEXT, gene TEXT, source TEXT)")
        connection.executemany("INSERT INTO proteins VALUES (?, ?, ?, ?)", [
            (0, "Uncharacterized protein", None, "profile"),
            (1, "Cellular tumor antigen p53", "TP53", "curated"),
            (3, "Hypothetical protein", None, "profile"),
        ])
    snapshot = path.read_bytes()
    _, receipt = run_enrichment(
        ["B5W0T1", "P04637", "A0A7C5SD50", "A0A5M4D410"],
        entries="IPR000001\tFamily\tSpecific family\n",
        hits="B5W0T1\tIPR000001\tfamily\tPF00001\t1\t20\n"
             "A0A7C5SD50\tIPR000001\tfamily\tPF00001\t1\t20\n",
        sqlite=path,
    )
    assert path.read_bytes() == snapshot
    audit = receipt["before_after"]
    assert audit["n_generic_before"] == audit["n_generic_to_specific"] == audit["n_missing_to_specific"] == 1
    assert [spot["uniprot"] for spot in audit["spot_checks"]] == list(SPOT_CHECKS)
    spots = {spot["uniprot"]: spot for spot in audit["spot_checks"]}
    assert spots["B5W0T1"]["before"]["title"] == "Uncharacterized protein"
    assert spots["B5W0T1"]["after"]["title"] == "Specific family"
    assert spots["P04637"]["before"]["title"] == "Cellular tumor antigen p53"
    assert spots["P04637"]["after"] is None
    assert spots["D6XY15"]["dom_id"] is None


@pytest.mark.parametrize(("original", "expected"), [
    ("tRNA methyltransferase", "tRNA methyltransferase"),
    ("D-alanine--D-serine ligase VanL", "D-alanine--D-serine ligase VanL"),
    ("RNA-guided endonuclease IscB", "RNA-guided endonuclease IscB"),
    (" type VII CRISPR-associated protein Cas14 ", "Type VII CRISPR-associated protein Cas14"),
    ("dsRNA binding", "dsRNA binding"),
    ("ssDNA nuclease", "ssDNA nuclease"),
    ("dUTP diphosphatase", "dUTP diphosphatase"),
    ("p53", "p53"),
    ("cAMP receptor protein", "cAMP receptor protein"),
    ("NADH dehydrogenase", "NADH dehydrogenase"),
    ("2-dehydropantoate reductase", "2-dehydropantoate reductase"),
])
def test_title_capitalization(original, expected):
    assert format_title(original) == expected
