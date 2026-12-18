import gzip
import io
import tarfile

from bin.prepare_kofam import main

KO_LIST = (
    "knum\tthreshold\tscore_type\tprofile_type\tF-measure\tnseq\tnseq_used\talen\tmlen\teff_nseq\tre/pos\tdefinition\n"
    "K00001\t172.67\tdomain\tall\t0.9\t10\t10\t300\t250\t2.0\t0.5\talcohol dehydrogenase [EC:1.1.1.1]\n"
    "K00002\t300.10\tfull\tall\t0.9\t10\t10\t300\t250\t2.0\t0.5\talcohol dehydrogenase (NADP+) [EC:1.1.1.2]\n"
    "K00003\t-\t-\t-\t-\t1\t1\t-\t-\t-\t-\thomoserine dehydrogenase [EC:1.1.1.3]\n"
)


def profile(ko):
    return (
        "HMMER3/f [3.4 | Aug 2023]\n"
        f"NAME  {ko}\n"
        "LENG  10\n"
        "ALPH  amino\n"
        "CKSUM 12345\n"
        "STATS LOCAL MSV       -8.1  0.71\n"
        "HMM          A        C\n"
        "//\n"
    )


def test_desc_and_ga_lines(tmp_path):
    with tarfile.open(tmp_path / "profiles.tar.gz", "w:gz") as tar:
        for name, text in (
            ("profiles/K00001.hmm", profile("K00001")),
            ("profiles/K00002.hmm", profile("K00002")),
            ("profiles/K00003.hmm", profile("K00003")),
            ("profiles/prokaryote.hal", "K00001.hmm\n"),
        ):
            data = text.encode()
            info = tarfile.TarInfo(name)
            info.size = len(data)
            tar.addfile(info, io.BytesIO(data))
    with gzip.open(tmp_path / "ko_list.gz", "wt") as file_out:
        file_out.write(KO_LIST)

    main(tmp_path / "profiles.tar.gz", tmp_path / "ko_list.gz", tmp_path / "kofam")

    hmm = (tmp_path / "kofam" / "kofam_modified.hmm").read_text()
    assert hmm == (
        profile("K00001")
        .replace("LENG", "DESC  alcohol dehydrogenase [EC:1.1.1.1]\nLENG")
        .replace("STATS", "GA    172.67 172.67\nSTATS")
        + profile("K00002")
        .replace("LENG", "DESC  alcohol dehydrogenase (NADP+) [EC:1.1.1.2]\nLENG")
        .replace("STATS", "GA    300.10 25.0\nSTATS")
    )
    assert (tmp_path / "kofam" / "ko_list").read_text() == KO_LIST
