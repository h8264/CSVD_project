
# warp FA to MNI space with FSL tbss pipeline
for s in ${workingDir}/data/BL_network/*
do
    echo ${s##*/} >> to_process.txt  
done

mapfile -t toProcess < "${workingDir}/script/to_process.txt"
for subj in ${toProcess[*]}
do
s=${workingDir}/data/BL_network/$subj
cd ${s}
tbss_1_preproc *_FA.nii.gz
tbss_2_reg -T
done

# apply the FA-to-MNI matrix to FA image
norm_FA() {
    s=$1
    subj=${s}
    applywarp --ref=${FSLDIR}/data/standard/FMRIB58_FA_1mm --in=${workingDir}/data/BL_network/${subj}/origdata/dtifit_${subj}_FA.nii.gz --warp=${workingDir}/data/BL_network/${subj}/FA/dtifit_${subj}_FA_FA_to_target_warp.nii.gz --out=${workingDir}/data/FAwarped/dtifit_${subj}_FA_FA_to_target.nii.gz
}
mapfile -t toProcess < "${workingDir}/script/to_process.txt"
export -f norm_FA
parallel -j 20 norm_FA {} ::: "${toProcess[@]}"

# warp V1 and MD to MNI space with the transformation matrix from FA to MNI
norm_others() {
    s=$1
    subj=${s}
    vecreg -i ${workingDir}/data/BL_network/${subj}/dtifit_${subj}_V1.nii.gz -o ${workingDir}/data/FAwarped/dtifit_${subj}_V1_V1_to_target.nii.gz -r ${FSLDIR}/data/standard/FMRIB58_FA_1mm -w ${workingDir}/data/BL_network/${subj}/FA/dtifit_${subj}_FA_FA_to_target_warp.nii.gz
    applywarp --ref=${FSLDIR}/data/standard/FMRIB58_FA_1mm --in=${workingDir}/data/BL_network/${subj}/dtifit_${subj}_MD.nii.gz --warp=${workingDir}/data/BL_network/${subj}/FA/dtifit_${subj}_FA_FA_to_target_warp.nii.gz --out=${workingDir}/data/FAwarped/dtifit_${subj}_MD_MD_to_target.nii.gz
}
mapfile -t toProcess < "${workingDir}/script/to_process.txt"
export -f norm_others
parallel -j 10 norm_others {} ::: "${toProcess[@]}"

# warp dxyz to MNI space with the transformation matrix from FA to MNI
norm_others() {
    s=$1
    subj=${s}
    vecreg --ref=${FSLDIR}/data/standard/FMRIB58_FA_1mm --input=${workingDir}/data/BL_network/${subj}/dtifit_${subj}_tensor.nii.gz -w=${workingDir}/data/BL_network/${subj}/FA/dtifit_${subj}_FA_FA_to_target_warp.nii.gz --out=${workingDir}/data/FAwarped/dtifit_${subj}_tensor_to_target.nii.gz
}
mapfile -t toProcess < "/public/home/pren/IMAGEN/script/to_process.txt"
export -f norm_others
parallel -j 10 norm_others {} ::: "${toProcess[@]}"


# extract dxyz metric
extract_dxyz() {
    s=$1
    subj=${s}
    fslroi ${workingDir}/data/BL_network/${subj}/dtifit_${subj}_tensor_to_target.nii.gz  ${workingDir}/data/BL_network/${subj}/dtifit_${subj}_Dxx_Dxx_to_target.nii.gz 0 1
    fslroi ${workingDir}/data/BL_network/${subj}/dtifit_${subj}_tensor_to_target.nii.gz  ${workingDir}/data/BL_network/${subj}/dtifit_${subj}_Dyy_Dyy_to_target.nii.gz 3 1
    fslroi ${workingDir}/data/BL_network/${subj}/dtifit_${subj}_tensor_to_target.nii.gz  ${workingDir}/data/BL_network/${subj}/dtifit_${subj}_Dzz_Dzz_to_target.nii.gz 5 1
}
mapfile -t toProcess < "${workingDir}/script/to_process.txt"
export -f extract_dxyz
parallel -j 20 extract_dxyz {} ::: "${toProcess[@]}"



# convert voi to nifti with code
voi2nifti()

# generate probability mask for ROIs
fslmerge -t combined_masks_L_proj.nii.gz /public/home/pren/IMAGEN/mask/select_roi_manual/dtifit_*_L_proj.nii
fslmaths combined_masks_L_proj.nii.gz -Tmean probability_mask_L_proj.nii
fslmerge -t combined_masks_R_proj.nii.gz /public/home/pren/IMAGEN/mask/select_roi_manual/dtifit_*_R_proj.nii
fslmaths combined_masks_R_proj.nii.gz -Tmean probability_mask_R_proj.nii
fslmerge -t combined_masks_L_asso.nii.gz /public/home/pren/IMAGEN/mask/select_roi_manual/dtifit_*_L_asso.nii
fslmaths combined_masks_L_asso.nii.gz -Tmean probability_mask_L_asso.nii
fslmerge -t combined_masks_R_asso.nii.gz /public/home/pren/IMAGEN/mask/select_roi_manual/dtifit_*_R_asso.nii
fslmaths combined_masks_R_asso.nii.gz -Tmean probability_mask_R_asso.nii

# get thresholded binary mask
thrs=(0.2 0.3 0.4 0.5 0.6 0.7 0.8)
for s in probability_mask*
do
    prefix=${s/.nii.gz/}
    stats=`fslstats ${s} -R`
    max_value=$(echo $stats | awk '{print $2}')
    for t in "${thrs[@]}"
    do
        threshold=$(echo "scale=6; ${t} * ${max_value}" | bc)
        fslmaths $s -thr $threshold ${prefix}_${t}.nii.gz
    done
done

# generate values required by ALPS index
while read i; 
do 
    subj=${i}
    a=`fslstats ${workingDir}/data/FAwarped/dtifit_${subj}_Dxx_Dxx_to_target.nii.gz -k /public/home/pren/IMAGEN/mask/probability_mask_L_proj_0.4.nii.gz -M`
    b=`fslstats ${workingDir}/data/FAwarped/dtifit_${subj}_Dxx_Dxx_to_target.nii.gz -k /public/home/pren/IMAGEN/mask/probability_mask_R_proj_0.4.nii.gz -M`
    c=`fslstats ${workingDir}/data/FAwarped/dtifit_${subj}_Dxx_Dxx_to_target.nii.gz -k /public/home/pren/IMAGEN/mask/probability_mask_L_asso_0.4.nii.gz -M`
    d=`fslstats ${workingDir}/data/FAwarped/dtifit_${subj}_Dxx_Dxx_to_target.nii.gz -k /public/home/pren/IMAGEN/mask/probability_mask_R_asso_0.4.nii.gz -M`
    echo ${a},${b},${c},${d} >> /public/home/pren/IMAGEN/data/Dxx1.txt
done < /public/home/pren/IMAGEN/data/used_subjs1.txt

while read i; 
do 
    subj=${i}
    a=`fslstats ${workingDir}/data/FAwarped/dtifit_${subj}_Dyy_Dyy_to_target.nii.gz -k /public/home/pren/IMAGEN/mask/probability_mask_L_proj_0.4.nii.gz -M`
    b=`fslstats ${workingDir}/data/FAwarped/dtifit_${subj}_Dyy_Dyy_to_target.nii.gz -k /public/home/pren/IMAGEN/mask/probability_mask_R_proj_0.4.nii.gz -M`
    c=`fslstats ${workingDir}/data/FAwarped/dtifit_${subj}_Dyy_Dyy_to_target.nii.gz -k /public/home/pren/IMAGEN/mask/probability_mask_L_asso_0.4.nii.gz -M`
    d=`fslstats ${workingDir}/data/FAwarped/dtifit_${subj}_Dyy_Dyy_to_target.nii.gz -k /public/home/pren/IMAGEN/mask/probability_mask_R_asso_0.4.nii.gz -M`
    echo ${a},${b},${c},${d} >> /public/home/pren/IMAGEN/data/Dyy1.txt
done < /public/home/pren/IMAGEN/data/used_subjs1.txt

while read i; 
do 
    subj=${i}
    a=`fslstats ${workingDir}/data/FAwarped/dtifit_${subj}_Dzz_Dzz_to_target.nii.gz -k /public/home/pren/IMAGEN/mask/probability_mask_L_proj_0.4.nii.gz -M`
    b=`fslstats ${workingDir}/data/FAwarped/dtifit_${subj}_Dzz_Dzz_to_target.nii.gz -k /public/home/pren/IMAGEN/mask/probability_mask_R_proj_0.4.nii.gz -M`
    c=`fslstats ${workingDir}/data/FAwarped/dtifit_${subj}_Dzz_Dzz_to_target.nii.gz -k /public/home/pren/IMAGEN/mask/probability_mask_L_asso_0.4.nii.gz -M`
    d=`fslstats ${workingDir}/data/FAwarped/dtifit_${subj}_Dzz_Dzz_to_target.nii.gz -k /public/home/pren/IMAGEN/mask/probability_mask_R_asso_0.4.nii.gz -M`
    echo ${a},${b},${c},${d} >> /public/home/pren/IMAGEN/data/Dzz1.txt
done < /public/home/pren/IMAGEN/data/used_subjs1.txt

# calculate ALPS index 
ALPS.m
