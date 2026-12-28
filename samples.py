from urllib.request import Request,urlopen
from pathlib import Path
import struct,tempfile,concurrent.futures
root='https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/'
cache=Path(tempfile.gettempdir())/'ScrollLab-1667-review28'
cache.mkdir(exist_ok=True)
