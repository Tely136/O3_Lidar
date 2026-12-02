import argparse
from datetime import date
from pathlib import Path

import earthaccess


def download_tolnet(start_date: date, end_date: date, site_folder: Path, product: str):
    """Download the Earthdata collection's granules for an inclusive UTC date range."""
    if start_date > end_date:
        raise ValueError("The start date must be on or before the end date.")

    date_range = f"{start_date} through {end_date} UTC"
    results = earthaccess.search_data(
        short_name=product,
        temporal=(f"{start_date}T00:00:00Z", f"{end_date}T23:59:59Z"),
        count=-1,
    )
    if not results:
        print(f"{product}: no granules found for {date_range}.")
        return []

    earthaccess.login(strategy="netrc")
    site_folder.mkdir(parents=True, exist_ok=True)
    files = earthaccess.download(results, str(site_folder))
    print(f"{product} for {date_range}: {len(files)} files in {site_folder}")
    return files


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Download TOLNet lidar data for an inclusive UTC date range.")
    parser.add_argument("start_date", type=date.fromisoformat, help="First UTC date (YYYY-MM-DD)")
    parser.add_argument("end_date", type=date.fromisoformat, help="Last UTC date (YYYY-MM-DD)")
    parser.add_argument("site_folder", type=Path, help="Folder for this site's files")
    parser.add_argument("product", help="Earthdata collection short name")
    args = parser.parse_args()
    download_tolnet(args.start_date, args.end_date, args.site_folder, args.product)
