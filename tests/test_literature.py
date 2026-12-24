import datetime as dt
import json

import pytest

from pipeline.literature import poll

WATCH = json.loads(poll.WATCH.read_text())
FEED = b"""<feed xmlns="http://www.w3.org/2005/Atom">
<entry><id>http://arxiv.org/abs/2607.09460v2</id><published>2026-07-10T01:00:00Z</published>
<title>Project Hephaistos -- IV.
  JWST</title><summary>Two Dyson sphere candidates.</summary><author><name>E. Zackrisson</name></author></entry>
<entry><id>http://arxiv.org/api/errors#x</id><title>Error</title><summary>bad query</summary></entry></feed>"""


def paper(text, day=1):
    return {"id": text, "title": text, "abstract": "", "authors": [], "submitted": f"2026-12-{day:02d}T00:00:00Z"}


def test_parse_skips_error_entries_and_versions():
    got = poll.parse(FEED)
    assert [p["id"] for p in got] == ["2607.09460"] and got[0]["title"] == "Project Hephaistos -- IV. JWST"


def test_objects_match_whole_numbers_only():
    assert poll.matches(paper("Gaia DR3 878865864858858752 has a disc"), WATCH)["objects"] == ["878865864858858752"]
    assert poll.matches(paper("The planet of KIC 14303339"), WATCH)["objects"] == []


@pytest.mark.parametrize("text,search", [
    ("A Systematic Search for Main-Sequence Dipper Stars", "C odd dips"),
    ("Gaia DR3 Limits on Stellar Engine Technosignatures", "S stellar engines"),
    ("Gaia white dwarfs with infrared excess", "W white dwarfs"),
    ("Possible Photometric Signatures: The Clarke Exobelt", "B Clarke belts"),
])
def test_known_papers_are_found(text, search):
    assert search in poll.matches(paper(text), WATCH)["searches"]


def test_an_ordinary_paper_is_not_a_match():
    assert not any(poll.matches(paper("Mass function of galaxy clusters at z = 1"), WATCH).values())


def test_paging_stops_at_the_last_run():
    pages = {0: [paper("a", 20), paper("b", 19)], poll.PAGE: [paper("c", 18), paper("d", 10)]}
    got, complete = poll.new_papers(dt.datetime(2026, 12, 15, tzinfo=dt.timezone.utc), pages.__getitem__, pause=0)
    assert sorted(p["id"] for p in got) == ["a", "b", "c"] and complete


def test_too_many_papers_is_reported():
    got, complete = poll.new_papers(dt.datetime(2026, 1, 1, tzinfo=dt.timezone.utc), lambda s: [paper(str(s), 20)], pause=0)
    assert len(got) == poll.MAX_PAGES and not complete
