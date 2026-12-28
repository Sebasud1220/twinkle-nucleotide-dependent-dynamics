#!/usr/bin/env python3
"""Copy Drive downloads into inputs/ (read-only), in the order they were fetched, with sha256 provenance."""
import glob, hashlib, json, os, shutil, sys
SRC = sys.argv[1]
order = []
def add(sub, name, fid): order.append((sub, name, fid))
g,c,u = 'wt_6gtp_6mg','wt_6ctp_6mg','wt_6utp_6mg_fork'
add(g,f'fold_{g}_model_0.cif','184NovvDaAX6UVBsw04BWnXNQ-6KzP9Fb')
add('../manuscript','Twinkle_NAR_typeset.pdf','1GYeuZ1SdaKmFSNNzuQyTMNDNU2Klz1Tr')
add(g,f'fold_{g}_job_request.json','1EeO83kQQ5IaIJiiKQrURlPlY8jWIhhw8')
for n,f in ((4,'1nCGB913i4L4YixPOPJUecz1C8QJmd_4q'),(1,'1sX1bQ40ZJxzHeBJnN702aH5bnlOJTbAw'),(3,'1v7FE0236cndTsw5AUTHvxA4JItJPdsqH'),(2,'1OE-WIldbbxVW3wblJDDQn3p5JRlk5fUw')): add(g,f'fold_{g}_model_{n}.cif',f)
for n,f in enumerate(('1Y0jgtvaJj6fFqq528MIfQ4TAifRZxPwe','1rla7DUxptkhos6MKw8oK7KPVnxuYlCUz','1XhFa4EnR_6Vpg-mv4SEbz2aSe599e_yi','1oYprpMF4cKZHFm_VyogT6klTjn7-6Fm4','1UIe5VAsmq2ZpD4XJQLq1B41_a0i6EODo')): add(c,f'fold_{c}_model_{n}.cif',f)
for n,f in enumerate(('12RXY9_UhsQaZajDLIapCyK0fuFyY_5jZ','1WVFrxBwlGiOJP0iv7vxmr2YNzgFIzLCr','11GZzfp82qnbCoQwhHWEuriOkeP4C8TPR','1fJCRrndPEhCR1hSfGGCx6YY52m2BbSKe','1R42fx6Nwo0ptuUBMlqupyq_pHKPvNI2c')): add(u,f'fold_{u}_model_{n}.cif',f)
for n,f in enumerate(('1oAWpbQzBHLstusBD9G1gLejLf4CRFYkj','17Ut9WD7qYi9p7NrbKzMNRhUhgZRmReBV','15OTVcFpq9LT4qorPp8QeNObBPleoRiLu','1rw2eTR9VGQ1nek_OlgnvcOvnEgeGcvIS','1LEMsZ2cFmG27aQw7yZOwKr8QEKs4KvQ1')): add(g,f'fold_{g}_summary_confidences_{n}.json',f)
for n,f in enumerate(('1-bGTFY_23PGBInXkIAuGzxbUQYqfO6Kc','1qlflLh2yfRlhP00_F902w75iSm2kw9uG','1ZqaiclRI3jHsfNSCVMjKD9XuXx-eTxKw','1EArC3ABFu3lN5ArxwVrFyuoDdBLXDT0-','1Xk_WWvLV-NUHTAkUyGA-1fhnJCia04JP')): add(c,f'fold_{c}_summary_confidences_{n}.json',f)
add(c,f'fold_{c}_job_request.json','1A0_DjBA92T23oHd0rv0bQNDoSdq6t9f6')
prev='../../parameters/previous_pilot_oct2026'
add(prev,'run_pocket_md.py','1IdvsdmJEimO74hcPS47VU3ku08JPCcQk'); add(prev,'pocket_analysis.py','1k5KgoCUCpsB4oCxRsUzec51THrPg9Ijm'); add(prev,'TWINKLE_MD_Experiment1_Cloud.ipynb','1pgC6NLCKG9L89GzCHPACCiqJZQNKqAVy')
for n,f in enumerate(('1wHstlDwkffwctOBicR5HopK28lFIcubn','1o-9tUrAULD6CVhyqe9E5jNif73ch2QbX','10Cr77R7cdMNcmctLaQcJqYjaNLbQOEri','17O8yZuGkNKURBe7nXoNrQbH0DNWKJCkZ','10rF0gzIEKBgxZOxC3ckctbLjTOFbcSWQ')): add(u,f'fold_{u}_summary_confidences_{n}.json',f)
add(u,f'fold_{u}_job_request.json','17_mWWIpVCDlRGezhaJ8zsndi8u1pInXF')
blobs = sorted(glob.glob(os.path.join(SRC,'mcp-Google_Drive-blob-*')), key=lambda p:int(os.path.basename(p).split('-')[3]))
assert len(blobs)==len(order),(len(blobs),len(order))
prov=[]
for b,(sub,name,fid) in zip(blobs,order):
    d=os.path.normpath(os.path.join('inputs/af3',sub)); os.makedirs(d,exist_ok=True); dst=os.path.join(d,name)
    data=open(b,'rb').read()
    if name.endswith('.cif'): assert b'_atom_site.' in data and name[5:15].encode() in data[:4000] or b'data_' in data[:3000],name
    if name.endswith('.pdf'): assert data[:4]==b'%PDF',name
    if name.endswith('.json'): json.loads(data)
    if not os.path.exists(dst): open(dst,'wb').write(data); os.chmod(dst,0o444)
    prov.append(dict(path=dst,drive_id=fid,sha256=hashlib.sha256(data).hexdigest(),bytes=len(data)))
json.dump(prov,open('inputs/provenance_drive.json','w'),indent=1)
print(len(prov),'files')
