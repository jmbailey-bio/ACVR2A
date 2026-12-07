"""Retrieve article-level bibliographic identifiers from NCBI PubMed XML."""
import csv
import xml.etree.ElementTree as ET
from primary import ROOT, eutil

IDS = """
33789009 36877098 40167274 41025556 23984728 23883378 26699168 42520828
43115008 43071796 42770225 43071798 42999959 42705705 43117741
40766446 40894071
40651463
""".split()


def main():
    path = eutil("efetch", "referenced.xml", db="pubmed", id=",".join(IDS), retmode="xml")
    rows = {}
    for article in ET.parse(path).findall("PubmedArticle"):
        citation = article.find("./MedlineCitation")
        art = citation.find("Article")
        pmid = citation.findtext("PMID")
        date = art.find("Journal/JournalIssue/PubDate")
        online = art.find("ArticleDate")
        status = article.findtext("./PubmedData/PublicationStatus") or ""
        rows[pmid] = {
            "pmid": pmid,
            "doi": article.findtext("./PubmedData/ArticleIdList/ArticleId[@IdType='doi']") or "",
            "first_author": (art.findtext("AuthorList/Author/LastName") or "") + " " + (art.findtext("AuthorList/Author/Initials") or ""),
            "title": "".join(art.find("ArticleTitle").itertext()),
            "journal": art.findtext("Journal/ISOAbbreviation") or "",
            "issue_date": " ".join(x.text or "" for x in date) if date is not None else "",
            "online_date": "-".join(x.text or "" for x in online) if online is not None else "",
            "pubmed_status": status,
        }
    missing = [i for i in IDS if i not in rows]
    if missing:
        raise ValueError(f"PubMed did not return {missing}")
    with (ROOT / "acvr2a_primary_literature.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[IDS[0]]))
        writer.writeheader()
        writer.writerows(rows[i] for i in IDS)


if __name__ == "__main__":
    main()
