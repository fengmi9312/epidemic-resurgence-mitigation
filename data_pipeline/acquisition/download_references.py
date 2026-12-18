"""Download the curated second-wave-control literature library.

Main articles are renamed to match their paper directory.  Supplementary
files retain the filenames published by the source repository.  PMC articles
are retrieved from the public PMC Open Access S3 dataset so the complete set
of JATS-listed supplementary files can be acquired reproducibly.
"""

from __future__ import annotations

import hashlib
import json
import re
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from datetime import datetime, timezone
from pathlib import Path


REPOSITORY_ROOT = Path(__file__).resolve().parents[2]
REFERENCE_ROOT = REPOSITORY_ROOT / "references"
PMC_BUCKET = "https://pmc-oa-opendata.s3.amazonaws.com"
USER_AGENT = "Containment-of-Second-Wave-Dynamics literature acquisition"


PMC_PAPERS = (
    {
        "pmcid": "PMC7095311",
        "folder": "2006 - Ferguson et al. - Strategies for mitigating an influenza pandemic",
        "doi": "10.1038/nature04795",
    },
    {
        "pmcid": "PMC2978681",
        "folder": "2010 - Matrajt and Longini - Optimizing vaccine allocation at different points in time during an epidemic",
        "doi": "10.1371/journal.pone.0013767",
    },
    {
        "pmcid": "PMC5609774",
        "folder": "2017 - Prem et al. - Projecting social contact matrices in 152 countries using contact surveys and demographic data",
        "doi": "10.1371/journal.pcbi.1005697",
    },
    {
        "pmcid": "PMC7164555",
        "folder": "2020 - Ferretti et al. - Quantifying SARS-CoV-2 transmission suggests epidemic control with digital contact tracing",
        "doi": "10.1126/science.abb6936",
    },
    {
        "pmcid": "PMC7164482",
        "folder": "2020 - Kissler et al. - Projecting the transmission dynamics of SARS-CoV-2 through the postpandemic period",
        "doi": "10.1126/science.abb5793",
    },
    {
        "pmcid": "PMC7775777",
        "folder": "2021 - Larremore et al. - Test sensitivity is secondary to frequency and turnaround time for COVID-19 screening",
        "doi": "10.1126/sciadv.abd5393",
    },
    {
        "pmcid": "PMC7963218",
        "folder": "2021 - Bubar et al. - Model-informed COVID-19 vaccine prioritization strategies by age and serostatus",
        "doi": "10.1126/science.abe6959",
    },
)


EXTERNAL_PAPERS = (
    {
        "folder": "2006 - Germann et al. - Mitigation strategies for pandemic influenza in the United States",
        "doi": "10.1073/pnas.0510978103",
        "pmcid": "PMC1458676",
        "landing_page": "https://pmc.ncbi.nlm.nih.gov/articles/PMC1458676/",
        "main_url": "https://europepmc.org/api/getPdf?pmcid=PMC1458676",
        "supplements": (),
        "unavailable_supplements": (
            "pnas_0601266103_index.html",
            "pnas_0601266103_1.pdf", "pnas_0601266103_2.pdf", "pnas_0601266103_3.pdf",
            "pnas_0601266103_4.pdf", "pnas_0601266103_5.pdf", "pnas_0601266103_6.pdf",
            "pnas_0601266103_7.pdf", "pnas_0601266103_8.pdf", "pnas_0601266103_9.pdf",
            "pnas_0601266103_10.pdf", "pnas_0601266103_11.pdf", "pnas_0601266103_12.pdf",
            "pnas_0601266103_13.pdf", "pnas_0601266103_14.pdf", "pnas_0601266103_15.pdf",
            "pnas_0601266103_16.pdf", "pnas_0601266103_18.pdf", "pnas_0601266103_19.pdf",
            "pnas_0601266103_01266Movie1.mov", "pnas_0601266103_01266Movie2.mov",
            "pnas_0601266103_01266Movie3.mov", "pnas_0601266103_01266Movie4.mov",
        ),
    },
    {
        "folder": "2006 - Glass et al. - Targeted social distancing design for pandemic influenza",
        "doi": "10.3201/eid1211.060255",
        "landing_page": "https://wwwnc.cdc.gov/eid/article/12/11/06-0255_article",
        "main_url": "https://wwwnc.cdc.gov/eid/article/12/11/pdfs/06-0255.pdf",
        "supplements": (),
    },
    {
        "folder": "2007 - Bootsma and Ferguson - The effect of public health measures on the 1918 influenza pandemic in U.S. cities",
        "doi": "10.1073/pnas.0611071104",
        "pmcid": "PMC1849868",
        "landing_page": "https://pmc.ncbi.nlm.nih.gov/articles/PMC1849868/",
        "main_url": "https://europepmc.org/api/getPdf?pmcid=PMC1849868",
        "supplements": (),
        "unavailable_supplements": ("pnas_0611071104_index.html", "pnas_0611071104_1.pdf"),
    },
    {
        "folder": "2007 - Hatchett et al. - Public health interventions and epidemic intensity during the 1918 influenza pandemic",
        "doi": "10.1073/pnas.0610941104",
        "pmcid": "PMC1849867",
        "landing_page": "https://pmc.ncbi.nlm.nih.gov/articles/PMC1849867/",
        "main_url": "https://europepmc.org/api/getPdf?pmcid=PMC1849867",
        "supplements": (),
        "unavailable_supplements": (
            "pnas_0610941104_index.html",
            "pnas_0610941104_10941Table7.xls", "pnas_0610941104_10941Table8.xls",
            "pnas_0610941104_10941Table9.xls", "pnas_0610941104_10941Table10.xls",
            "pnas_0610941104_10941Table11.xls",
        ),
    },
    {
        "folder": "2008 - Halloran et al. - Modeling targeted layered containment of an influenza pandemic in the United States",
        "doi": "10.1073/pnas.0706849105",
        "pmcid": "PMC2290797",
        "landing_page": "https://pmc.ncbi.nlm.nih.gov/articles/PMC2290797/",
        "main_url": "https://europepmc.org/api/getPdf?pmcid=PMC2290797",
        "supplements": (),
        "unavailable_supplements": (
            "pnas_0706849105_index.html", "pnas_0706849105_1.pdf",
            "pnas_0706849105_2.pdf", "pnas_0706849105_3.pdf",
        ),
    },
    {
        "folder": "2020 - Davies et al. - Age-dependent effects in the transmission and control of COVID-19 epidemics",
        "doi": "10.1038/s41591-020-0962-9",
        "landing_page": "https://www.nature.com/articles/s41591-020-0962-9",
        "main_url": "https://www.nature.com/articles/s41591-020-0962-9.pdf",
        "supplements": (
            (
                "41591_2020_962_MOESM1_ESM.pdf",
                "https://static-content.springer.com/esm/art%3A10.1038%2Fs41591-020-0962-9/MediaObjects/41591_2020_962_MOESM1_ESM.pdf",
            ),
        ),
        "acquisition_source": "Nature Medicine publisher website",
    },
    {
        "folder": "2021 - Acemoglu et al. - Optimal targeted lockdowns in a multigroup SIR model",
        "doi": "10.1257/aeri.20200590",
        "landing_page": "https://www.aeaweb.org/articles?id=10.1257/aeri.20200590",
        "main_url": "https://economics.mit.edu/sites/default/files/publications/Optimal%20Tageted%20Lockdowns%20in%20a%20Multi-Group%20SIR%20Mod.pdf",
        "supplements": (("15731.pdf", "https://www.aeaweb.org/content/file?id=15731"),),
        "acquisition_source": "MIT Economics author-hosted published article and AEA supplemental appendix",
    },
)


def _request(url: str) -> urllib.request.Request:
    return urllib.request.Request(url, headers={"User-Agent": USER_AGENT})


def _read_url(url: str) -> bytes:
    with urllib.request.urlopen(_request(url), timeout=120) as response:
        return response.read()


def _download(url: str, destination: Path) -> dict[str, object]:
    payload = _read_url(url)
    if destination.suffix.lower() == ".pdf" and not payload.startswith(b"%PDF"):
        raise RuntimeError(f"Expected PDF content from {url}, received {payload[:16]!r}")
    destination.parent.mkdir(parents=True, exist_ok=True)
    destination.write_bytes(payload)
    return {
        "filename": destination.name,
        "source_url": url,
        "bytes": len(payload),
        "sha256": hashlib.sha256(payload).hexdigest(),
    }


def _list_pmc_keys(pmcid: str) -> list[str]:
    query = urllib.parse.urlencode({"list-type": "2", "prefix": pmcid})
    root = ET.fromstring(_read_url(f"{PMC_BUCKET}/?{query}"))
    return [element.text for element in root.iter() if element.tag.endswith("Key") and element.text]


def _latest_pmc_version(pmcid: str, keys: list[str]) -> str:
    versions = {
        match.group(1)
        for key in keys
        if (match := re.match(rf"^{re.escape(pmcid)}\.(\d+)/", key))
    }
    if not versions:
        raise RuntimeError(f"No PMC Open Access package found for {pmcid}")
    return str(max(int(version) for version in versions))


def _supplement_filenames(xml_payload: bytes) -> list[str]:
    root = ET.fromstring(xml_payload)
    filenames: list[str] = []
    for element in root.iter():
        if not element.tag.endswith("supplementary-material"):
            continue
        for descendant in element.iter():
            for attribute, value in descendant.attrib.items():
                if attribute.endswith("href") and value and not urllib.parse.urlparse(value).scheme:
                    filename = Path(value).name
                    if filename not in filenames:
                        filenames.append(filename)
    return filenames


def _download_pmc_paper(paper: dict[str, str]) -> None:
    pmcid = paper["pmcid"]
    folder_name = paper["folder"]
    destination = REFERENCE_ROOT / folder_name
    keys = _list_pmc_keys(pmcid)
    version = _latest_pmc_version(pmcid, keys)
    prefix = f"{pmcid}.{version}/"
    version_keys = [key for key in keys if key.startswith(prefix)]
    main_key = next(key for key in version_keys if key == f"{prefix}{pmcid}.{version}.pdf")
    xml_key = next(key for key in version_keys if key == f"{prefix}{pmcid}.{version}.xml")
    xml_payload = _read_url(f"{PMC_BUCKET}/{urllib.parse.quote(xml_key, safe='/')}")
    supplementary_names = _supplement_filenames(xml_payload)

    files = [
        _download(
            f"{PMC_BUCKET}/{urllib.parse.quote(main_key, safe='/')}",
            destination / f"{folder_name}.pdf",
        )
    ]
    for filename in supplementary_names:
        matching_keys = [key for key in version_keys if Path(key).name == filename]
        if len(matching_keys) != 1:
            raise RuntimeError(f"Expected one PMC asset for {pmcid} supplement {filename}, found {matching_keys}")
        files.append(
            _download(
                f"{PMC_BUCKET}/{urllib.parse.quote(matching_keys[0], safe='/')}",
                destination / filename,
            )
        )

    metadata = {
        "title": folder_name.split(" - ", 2)[2],
        "doi": paper["doi"],
        "pmcid": pmcid,
        "landing_page": f"https://pmc.ncbi.nlm.nih.gov/articles/{pmcid}/",
        "acquisition_source": "PMC Open Access S3 dataset",
        "pmc_package_version": version,
        "downloaded_at_utc": datetime.now(timezone.utc).isoformat(),
        "files": files,
    }
    (destination / "source_metadata.json").write_text(json.dumps(metadata, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")


def _download_external_paper(paper: dict[str, object]) -> None:
    folder_name = str(paper["folder"])
    destination = REFERENCE_ROOT / folder_name
    files = [_download(str(paper["main_url"]), destination / f"{folder_name}.pdf")]
    for filename, url in paper["supplements"]:
        files.append(_download(url, destination / filename))
    metadata = {
        "title": folder_name.split(" - ", 2)[2],
        "doi": paper["doi"],
        "landing_page": paper["landing_page"],
        "acquisition_source": paper.get("acquisition_source", "publisher website"),
        "downloaded_at_utc": datetime.now(timezone.utc).isoformat(),
        "files": files,
    }
    if paper.get("pmcid"):
        metadata["pmcid"] = paper["pmcid"]
    if paper.get("unavailable_supplements"):
        metadata["unavailable_supplements"] = {
            "status": "Publisher/Europe PMC attachment endpoints were unavailable during acquisition",
            "filenames": list(paper["unavailable_supplements"]),
        }
    destination.mkdir(parents=True, exist_ok=True)
    (destination / "source_metadata.json").write_text(json.dumps(metadata, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")


def main() -> None:
    REFERENCE_ROOT.mkdir(parents=True, exist_ok=True)
    for paper in PMC_PAPERS:
        print(f"Downloading {paper['pmcid']}: {paper['folder']}", flush=True)
        _download_pmc_paper(paper)
    for paper in EXTERNAL_PAPERS:
        print(f"Downloading publisher copy: {paper['folder']}", flush=True)
        _download_external_paper(paper)


if __name__ == "__main__":
    main()
