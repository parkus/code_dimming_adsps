"""
Downloads EVL_*.fit.gz files from the LASP EVE level2b data archive.

Parameters:
    start_date (str): Start date in 'YYYY-MM-DD' format.
    end_date (str): End date in 'YYYY-MM-DD' format.
    save_dir (str): Local directory to save downloaded files.
"""

import os
import requests
from datetime import datetime, timedelta
from bs4 import BeautifulSoup
from tqdm import tqdm

base_url = "https://lasp.colorado.edu/eve/data_access/eve_data/products/level2b/"
save_dir='../data/eve_level2b_lightcurves'
start_date = '2010-05-01'
end_date = '2014-05-26'

os.makedirs(save_dir, exist_ok=True)

start_dt = datetime.strptime(start_date, "%Y-%m-%d")
end_dt = datetime.strptime(end_date, "%Y-%m-%d")
delta = timedelta(days=1)

dates = []
current_dt = start_dt
while current_dt <= end_dt:
    dates.append(current_dt)
    current_dt += delta

for date in tqdm(dates):
    year = date.strftime("%Y")
    doy = date.strftime("%j")  # Day of year as 3-digit string
    dir_url = f"{base_url}{year}/{doy}/"

    try:
        r = requests.get(dir_url)
        r.raise_for_status()
        soup = BeautifulSoup(r.text, "html.parser")

        for link in soup.find_all('a'):
            href = link.get('href')
            if href and href.startswith("EVL_") and href.endswith(".fit.gz"):
                file_url = dir_url + href
                local_path = os.path.join(save_dir, href)
                if not os.path.exists(local_path):
                    # print(f"Downloading {href} from {dir_url}")
                    with requests.get(file_url, stream=True) as fr:
                        fr.raise_for_status()
                        with open(local_path, 'wb') as f:
                            for chunk in fr.iter_content(chunk_size=8192):
                                f.write(chunk)
                else:
                    print(f"Already exists: {href}")
    except requests.HTTPError as e:
        print(f"Failed to access {dir_url}: {e}")