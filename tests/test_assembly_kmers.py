"""Tests for MEGAHIT/SPAdes k-mer selection (Module 03).

Regression guard: MEGAHIT aborts (exit 1) if any k-mer in --k-list exceeds
its hard maximum of 255. The PE300 extension list reaches 281, so the
selector must cap the emitted MEGAHIT k-mers at 255 or MEGAHIT fails on
every 300 bp dataset and the pipeline silently drops to SPAdes-only.
"""

from phageflow.modules.assembly import _kmers_for_read_length

_CONFIG_KMERS = "21,33,55,77,99,127"
MEGAHIT_K_MAX = 255


def _parse(csv: str) -> list[int]:
    return [int(k) for k in csv.split(",") if k.strip()]


def test_megahit_never_exceeds_255_at_pe300():
    """PE300 must not emit k=261 or k=281 (MEGAHIT would abort)."""
    _, megahit = _kmers_for_read_length(300, _CONFIG_KMERS)
    ks = _parse(megahit)
    assert ks, "MEGAHIT k-list must not be empty for PE300"
    assert max(ks) <= MEGAHIT_K_MAX
    assert 261 not in ks and 281 not in ks
    # effective max is 241 (list jumps 241 -> 261, so 255 cap drops 261/281)
    assert max(ks) == 241


def test_megahit_kmers_all_odd():
    for rl in (150, 250, 300):
        _, megahit = _kmers_for_read_length(rl, _CONFIG_KMERS)
        assert all(k % 2 == 1 for k in _parse(megahit)), f"even k at rl={rl}"


def test_megahit_kmers_below_read_length():
    for rl in (150, 250, 300):
        _, megahit = _kmers_for_read_length(rl, _CONFIG_KMERS)
        assert all(k < rl for k in _parse(megahit)), f"k >= read_length at rl={rl}"


def test_spades_capped_at_127():
    for rl in (150, 250, 300):
        spades, _ = _kmers_for_read_length(rl, _CONFIG_KMERS)
        assert all(k <= 127 for k in _parse(spades)), f"SPAdes k>127 at rl={rl}"


def test_pe150_has_no_extension():
    """Short reads: MEGAHIT list is just the base config k-mers (all <150)."""
    _, megahit = _kmers_for_read_length(150, _CONFIG_KMERS)
    assert _parse(megahit) == _parse(_CONFIG_KMERS)


def test_pe250_and_pe300_share_max_241():
    _, m250 = _kmers_for_read_length(250, _CONFIG_KMERS)
    _, m300 = _kmers_for_read_length(300, _CONFIG_KMERS)
    assert max(_parse(m250)) == 241
    assert max(_parse(m300)) == 241
