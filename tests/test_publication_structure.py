"""Submission contracts for the current Communications Chemistry article."""
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PAPER = ROOT / "paper/communications_chemistry_revision"


def test_every_main_figure_has_the_same_complete_legend_in_all_views():
    main = (PAPER / "main.tex").read_text()
    journal = (PAPER / "manuscript_submission.tex").read_text()
    proofs = (PAPER / "figure_proofs.tex").read_text()
    captions = [s.removeprefix(r"\caption{") for s in main.splitlines() if s.startswith(r"\caption{")]
    assert len(captions) == 5
    for source in (journal, proofs):
        assert captions == [s.removeprefix(r"\captionof{figure}{") for s in source.splitlines() if s.startswith(r"\captionof{figure}{")]
    assert journal.index(r"\bibliography{references}") < journal.index(r"\section*{Figure legends}")
    assert r"\includegraphics" not in journal


def test_supporting_figures_and_citations_resolve():
    main = (PAPER / "main.tex").read_text()
    si = (PAPER / "supplementary_information.tex").read_text()
    for source, count in [(main, 5), (si, 3)]:
        names = re.findall(r"\\includegraphics\[[^]]+\]\{([^}]+)\}", source)
        assert len(names) == count
        for name in names:
            assert (PAPER / "figures" / name).is_file()
            assert (PAPER / "figures" / Path(name).with_suffix(".svg")).is_file()
        labels = set(re.findall(r"\\label\{([^}]+)\}", source))
        assert set(re.findall(r"\\ref\{([^}]+)\}", source)) <= labels
    assert "selective PIMD" not in main + si
    bibliography = (PAPER / "references.bib").read_text()
    keys = set(re.findall(r"@\w+\{([^,]+),", bibliography))
    for citation in re.findall(r"\\cite\{([^}]+)\}", main + si):
        assert set(citation.split(",")) <= keys


def test_current_manuscript_and_si_are_separate_build_targets():
    makefile = (ROOT / "Makefile").read_text()
    for stem in ["main", "manuscript_submission", "supplementary_information", "figure_proofs"]:
        assert f"paper/communications_chemistry_revision/{stem}.tex" in makefile
    assert "make commschem-paper" in (ROOT / ".github/workflows/paper.yml").read_text()
    for stem in ["main", "supplementary_information"]:
        source = (PAPER / f"{stem}.tex").read_text()
        assert source.count(r"\documentclass") == source.count(r"\end{document}") == 1
