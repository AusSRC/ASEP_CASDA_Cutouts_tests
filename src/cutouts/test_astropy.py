import numpy as np
from astropy.io import fits
from datetime import datetime

url = "https://ingest.pawsey.org.au/cutoutpublic/SB75060.fits"
from astropy.io import fits
import s3fs

# Define S3 configuration
s3_options = {   
    "client_kwargs": {"endpoint_url": "https://ingest.pawsey.org.au"},
    "anon": True  # Set True as no authentication is required for the public file
}




# Open FITS file
s3_uri = "s3://cutoutpublic/SB75060.fits"
print("Fits URL set")


print("================Testing single frame now======================")

print("Testing at the beginning (0)")
with fits.open(s3_uri, use_fsspec=True, lazy_load_hdus=True, fsspec_kwargs=s3_options) as hdul: #Generally fits.open ensures use_fsspec is set to True
    print("Accessing Fits file at time: ", datetime.now())
    hdu = hdul[0]
    t1 = datetime.now()
    print("Fits accessed at time: ", t1)
    cut = np.asarray(hdu.section[0,:,:,:])   #
    t2 = datetime.now()
    print("Cut completed at time: ", t2)
    print("Total Time taken for cutout: ", t2-t1)
    print("Size of the cutout data in MB: ", (cut.nbytes/(1024*1024)))
    print(cut.shape, cut.dtype)

print("Testing at the Middle (144)")
with fits.open(s3_uri, use_fsspec=True, lazy_load_hdus=True, fsspec_kwargs=s3_options) as hdul:
    print("Accessing Fits file at time: ", datetime.now())
    hdu = hdul[0]
    t1 = datetime.now()
    print("Fits accessed at time: ", t1)
    cut = np.asarray(hdu.section[144,:,:,:])   #
    t2 = datetime.now()
    print("Cut completed at time: ", t2)
    print("Total Time taken for cutout: ", t2-t1)
    print("Size of the cutout data in MB: ", (cut.nbytes/(1024*1024)))
    print(cut.shape, cut.dtype)

print("Testing at the End (288)")
with fits.open(s3_uri, use_fsspec=True, lazy_load_hdus=True, fsspec_kwargs=s3_options) as hdul:
    print("Accessing Fits file at time: ", datetime.now())
    hdu = hdul[0]
    t1 = datetime.now()
    print("Fits accessed at time: ", t1)
    cut = np.asarray(hdu.section[-1,:,:,:])   #
    t2 = datetime.now()
    print("Cut completed at time: ", t2)
    print("Total Time taken for cutout: ", t2-t1)
    print("Size of the cutout data in MB: ", (cut.nbytes/(1024*1024)))
    print(cut.shape, cut.dtype)


print("================Testing 10% frequencies now======================")

print("Testing at the beginning (0:30)")
with fits.open(s3_uri, use_fsspec=True, lazy_load_hdus=True, fsspec_kwargs=s3_options) as hdul:
    print("Accessing Fits file at time: ", datetime.now())
    hdu = hdul[0]
    t1 = datetime.now()
    print("Fits accessed at time: ", t1)
    cut = np.asarray(hdu.section[0:28,:,:,:])   #
    t2 = datetime.now()
    print("Cut completed at time: ", t2)
    print("Total Time taken for cutout: ", t2-t1)
    print("Size of the cutout data in MB: ", (cut.nbytes/(1024*1024)))
    print(cut.shape, cut.dtype)

# exit()

print("Testing at the Middle (130:160)")
with fits.open(s3_uri, use_fsspec=True, lazy_load_hdus=True, fsspec_kwargs=s3_options) as hdul:
    print("Accessing Fits file at time: ", datetime.now())
    hdu = hdul[0]
    t1 = datetime.now()
    print("Fits accessed at time: ", t1)
    cut = np.asarray(hdu.section[130:160,:,:,:])   #
    t2 = datetime.now()
    print("Cut completed at time: ", t2)
    print("Total Time taken for cutout: ", t2-t1)
    print("Size of the cutout data in MB: ", (cut.nbytes/(1024*1024)))
    print(cut.shape, cut.dtype)

print("Testing at the End (258:288)")
with fits.open(s3_uri, use_fsspec=True, lazy_load_hdus=True, fsspec_kwargs=s3_options) as hdul:
    print("Accessing Fits file at time: ", datetime.now())
    hdu = hdul[0]
    t1 = datetime.now()
    print("Fits accessed at time: ", t1)
    cut = np.asarray(hdu.section[258:,:,:,:])   #
    t2 = datetime.now()
    print("Cut completed at time: ", t2)
    print("Total Time taken for cutout: ", t2-t1)
    print("Size of the cutout data in MB: ", (cut.nbytes/(1024*1024)))
    print(cut.shape, cut.dtype)



print("================Testing 20% frequencies now======================")

print("Testing at the beginning (0:60)")
with fits.open(s3_uri, use_fsspec=True, lazy_load_hdus=True, fsspec_kwargs=s3_options) as hdul:
    print("Accessing Fits file at time: ", datetime.now())
    hdu = hdul[0]
    t1 = datetime.now()
    print("Fits accessed at time: ", t1)
    cut = np.asarray(hdu.section[0:60,:,:,:])   #
    t2 = datetime.now()
    print("Cut completed at time: ", t2)
    print("Total Time taken for cutout: ", t2-t1)
    print("Size of the cutout data in MB: ", (cut.nbytes/(1024*1024)))
    print(cut.shape, cut.dtype)

print("Testing at the Middle (115:175)")
with fits.open(s3_uri, use_fsspec=True, lazy_load_hdus=True, fsspec_kwargs=s3_options) as hdul:
    print("Accessing Fits file at time: ", datetime.now())
    hdu = hdul[0]
    t1 = datetime.now()
    print("Fits accessed at time: ", t1)
    cut = np.asarray(hdu.section[115:175,:,:,:])   #
    t2 = datetime.now()
    print("Cut completed at time: ", t2)
    print("Total Time taken for cutout: ", t2-t1)
    print("Size of the cutout data in MB: ", (cut.nbytes/(1024*1024)))
    print(cut.shape, cut.dtype)

print("Testing at the End (228:288)")
with fits.open(s3_uri, use_fsspec=True, lazy_load_hdus=True, fsspec_kwargs=s3_options) as hdul:
    print("Accessing Fits file at time: ", datetime.now())
    hdu = hdul[0]
    t1 = datetime.now()
    print("Fits accessed at time: ", t1)
    cut = np.asarray(hdu.section[228:,:,:,:])   #
    t2 = datetime.now()
    print("Cut completed at time: ", t2)
    print("Total Time taken for cutout: ", t2-t1)
    print("Size of the cutout data in MB: ", (cut.nbytes/(1024*1024)))
    print(cut.shape, cut.dtype)