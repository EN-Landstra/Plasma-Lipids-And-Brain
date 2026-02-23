
#all lipids 
# mris_preproc in FWHM = 15
mris_preproc --fsgd VBA_DT1.fsgd --cache-in thickness.fwhm15.fsaverage --target fsaverage --hemi lh --out lh.thickness.DT1.15.mgh
mris_preproc --fsgd VBA_DT1.fsgd --cache-in thickness.fwhm15.fsaverage --target fsaverage --hemi rh --out rh.thickness.DT1.15.mgh
