"""Merge compare outputs: the original 7 cities (compareA, cmp7) and the other PLATEAU cities (compareX). usage: mergeX.py <out> <dir> [dir ...]"""
import pandas as pd, sys, os
OUT=sys.argv[1]; os.makedirs(OUT,exist_ok=True)
for f in ['city_summary.csv','ward_values.csv','distance_bands.csv','smallarea_values.csv']:
    X=pd.concat([pd.read_csv(f'{d}/{f}',dtype={'city':str,'muni':str,'KEY_CODE':str}) for d in sys.argv[2:]],ignore_index=True)
    k=[c for c in ['city','variant','muni','KEY_CODE','band'] if c in X.columns]; X=X.drop_duplicates(k,keep='last'); X.to_csv(f'{OUT}/{f}',index=False); print(f,len(X),X.city.nunique())
