import earthaccess

earthaccess.login(strategy="netrc")

results = earthaccess.search_data(
    short_name='TEMPO_O3PROF_L2',
    version='V04',
    bounding_box=(-74.4, 40.5, -73.5, 41),
    temporal=("2026-01-01", "2026-11-30"),
    count=-1
)

print(results)

files = earthaccess.download(results, "D:\\data\\tempo\\o3")
print(f"Downloaded files: {files}")
