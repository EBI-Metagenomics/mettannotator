from bin.kofam_to_kos import main

DOMTBLOUT = (
    "#                                                                            --- full sequence ---\n"
    "# target name accession tlen query name accession qlen E-value score bias # of c-Evalue\n"
    "#------------------- ---------- ----- ------------------- ---------- -----\n"
    "P1 - 450 K00001 - 380 1e-120 400.1 0.2 1 1 1e-118 395.0\n"
    # a second domain of the same KO on the same protein counts once
    "P1 - 450 K00001 - 380 1e-120 400.1 0.2 2 2 1e-20 60.0\n"
    # a protein can have several KOs
    "P2 - 300 K00002 - 290 1e-80 280.0 0.1 1 1 1e-80 279.0\n"
    "P2 - 300 K00003 - 295 1e-60 210.0 0.1 1 1 1e-60 209.0\n"
    "P3 - 310 K00002 - 290 1e-90 300.0 0.1 1 1 1e-90 299.0\n"
    "\n"
    "# Program:         hmmsearch\n"
    "# [ok]\n"
)
KO_LIST = (
    "knum\tthreshold\tscore_type\tprofile_type\tF-measure\tnseq\tnseq_used\talen\tmlen"
    "\teff_nseq\tre/pos\tdefinition\n"
    "K00001\t340.20\tdomain\tall\t0.4\t1\t1\t1\t1\t1\t0.5\talcohol dehydrogenase [EC:1.1.1.1]\n"
    "K00002\t200.00\tfull\tall\t0.4\t1\t1\t1\t1\t1\t0.5\talcohol dehydrogenase (NADP+) [EC:1.1.1.2]\n"
    "K00003\t150.00\tfull\tall\t0.4\t1\t1\t1\t1\t1\t0.5\thomoserine dehydrogenase [EC:1.1.1.3]\n"
)


def run(tmp_path, domtblout_text):
    domtblout = tmp_path / "in.domtblout"
    domtblout.write_text(domtblout_text)
    ko_list = tmp_path / "ko_list"
    ko_list.write_text(KO_LIST)
    prefix = str(tmp_path / "G1")
    main(str(domtblout), str(ko_list), prefix)
    return (
        (tmp_path / "G1_kos_per_protein.tsv").read_text().splitlines(),
        (tmp_path / "G1_ko_summary.tsv").read_text().splitlines(),
        (tmp_path / "G1_kos.txt").read_text(),
    )


def test_kos_per_protein_summary_and_list(tmp_path):
    per_protein, summary, kos = run(tmp_path, DOMTBLOUT)

    assert per_protein == [
        "protein_id\tkos",
        "P1\tK00001",
        "P2\tK00002,K00003",
        "P3\tK00002",
    ]
    # proteins per KO, most frequent first, with the ko_list description
    assert summary == [
        "ko\tdescription\tproteins",
        "K00002\talcohol dehydrogenase (NADP+) [EC:1.1.1.2]\t2",
        "K00001\talcohol dehydrogenase [EC:1.1.1.1]\t1",
        "K00003\thomoserine dehydrogenase [EC:1.1.1.3]\t1",
    ]
    assert kos == "K00001,K00002,K00003"


def test_no_hits(tmp_path):
    per_protein, summary, kos = run(tmp_path, "# only comments\n# [ok]\n")

    assert per_protein == ["protein_id\tkos"]
    assert summary == ["ko\tdescription\tproteins"]
    assert kos == ""
