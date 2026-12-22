#!/usr/bin/env python3
"""
Prefetch FDA drug labels for all drugs in the oncology biomarker table.

This script:
1. Reads unique drugs from fda_oncology_biomarkers.xlsx, dropping the "(1)", "(2)"
   row-number suffixes the FDA table adds when a drug has several biomarker rows
2. Fetches labels one drug at a time for drugs not already cached, using the same
   client and cache format the application uses. Requests are sequential because
   the OpenFDA API rate-limits concurrent requests, and the client reports a
   rate-limited request as "not found". Only successful lookups are cached.
3. Saves results to data/processing/labels/fda_labels.json
"""

import asyncio
import logging
import re
import sys
from pathlib import Path

# Add src to path for imports
sys.path.insert(0, str(Path(__file__).parent.parent / "src"))

import pandas as pd

from oncomind.api.fda_drugs import get_fda_label_cache, get_openfda_client
from oncomind.config.constants import PROCESSING_DATA_DIR, FDA_LABEL_PREFETCH_DELAY_SECONDS

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s - %(levelname)s - %(message)s"
)
logger = logging.getLogger(__name__)

ROW_SUFFIX_PATTERN = re.compile(r"\s*\(\d+\)\s*$")


async def prefetch(drugs: list[str]) -> list[str]:
    cache = get_fda_label_cache()
    client = get_openfda_client()
    not_found = []

    for i, drug in enumerate(drugs):
        if cache.get(drug) is not None:
            continue
        logger.info(f"[{i + 1}/{len(drugs)}] Fetching: {drug}")
        info = await client.get_label_info(drug)
        if info.api_success:
            cache.set(drug, info)
        else:
            not_found.append(drug)
        await asyncio.sleep(FDA_LABEL_PREFETCH_DELAY_SECONDS)

    cache.save()
    return not_found


def main():
    biomarker_file = PROCESSING_DATA_DIR / "fda_oncology_biomarkers.xlsx"
    df = pd.read_excel(biomarker_file)
    unique_drugs = sorted(
        {ROW_SUFFIX_PATTERN.sub("", str(d)).strip() for d in df["Drug"].dropna()}
    )

    logger.info(f"Found {len(unique_drugs)} unique drugs")

    not_found = asyncio.run(prefetch(unique_drugs))

    logger.info(f"Done. {len(unique_drugs) - len(not_found)}/{len(unique_drugs)} drugs have labels")
    if not_found:
        logger.warning(f"No label found for {len(not_found)} drugs:")
        for drug in not_found:
            logger.warning(f"  - {drug}")


if __name__ == "__main__":
    main()
