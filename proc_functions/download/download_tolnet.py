import earthaccess

earthaccess.login(strategy="netrc")

results = earthaccess.search_data(
    short_name='TOLNet_CCNY_Data',
    count=-1
)

print(results)

files = earthaccess.download(results, "C:\\Users\\tely1\\PhD\\data\\glass\\ccny")
print(f"Downloaded files: {files}")
