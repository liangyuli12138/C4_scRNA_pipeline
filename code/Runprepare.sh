
# shell script to run Getinfo.R and Pipeline_plot.R

while getopts "F:O:" opt
do
    case $opt in
        F)
            samplefile=$OPTARG
        ;;
        O)
            outdir=$OPTARG
            # echo "outdir is ${outdir} "
        ;;
        *)
            echo "check input"
        exit 1
        ;;
    esac 
done

# Run Getinfo.R

/share/appspace_data/shared_groups/BGI/01.Softwares/03.Soft_ALL/R-4.2.0/bin/Rscript /share/appspace_data/shared_groups/BGI/USERS/bgi_lily/Report/code/Getinfo.R \
-f ${samplefile} \
-o ${outdir}





# Run Pipeline_plot.R
mkdir -p ${outdir}/code

for samplename in `awk -F "\t" 'FNR>1 {print $1}' ${samplefile} | sort -u` ;
do

step=`awk -v samplename=${samplename} -F "\t" '$1==samplename {print $5}' ${samplefile} | sort -u`


if [[ $step =~ 1 ]]; then
# Pipeline_plot.R
echo "echo ==========start at : \`date\` ==========" > ${outdir}/code/Pipelie_plot_${samplename}.sh
echo "" >> ${outdir}/code/Pipelie_plot_${samplename}.sh
echo "/share/appspace_data/shared_groups/BGI/01.Softwares/03.Soft_ALL/R-4.2.0/bin/Rscript /share/appspace_data/shared_groups/BGI/USERS/bgi_lily/Report/code/Pipeline_plot.R \\
    -f ${outdir}/${samplename}/tmp.sample.info && \\" >> ${outdir}/code/Pipelie_plot_${samplename}.sh
echo "echo ==========end at : `date` ========== && \\" >> ${outdir}/code/Pipelie_plot_${samplename}.sh
echo "echo Still_waters_run_deep 1>&2 && \\" >> ${outdir}/code/Pipelie_plot_${samplename}.sh
echo "echo Still_waters_run_deep > ${outdir}/code/Pipelie_plot_${samplename}.sh.sign" >> ${outdir}/code/Pipelie_plot_${samplename}.sh
fi

if [[ $step =~ 2 ]]; then
# Decontamination.R
touch ${outdir}/code/Decontamination_${samplename}.sh
echo "echo ==========start at : \`date\` ==========" > ${outdir}/code/Decontamination_${samplename}.sh
echo "" >> ${outdir}/code/Decontamination_${samplename}.sh
echo "/share/appspace_data/shared_groups/BGI/01.Softwares/03.Soft_ALL/R-4.2.0/bin/Rscript /share/appspace_data/shared_groups/BGI/USERS/bgi_lily/Report/code/Decontamination.R \\
    -f ${outdir}/${samplename}/tmp.sample.info && \\" >> ${outdir}/code/Decontamination_${samplename}.sh
echo "echo ==========end at : `date` ========== && \\" >> ${outdir}/code/Decontamination_${samplename}.sh
echo "echo Still_waters_run_deep 1>&2 && \\" >> ${outdir}/code/Decontamination_${samplename}.sh
echo "echo Still_waters_run_deep > ${outdir}/code/Decontamination_${samplename}.sh.sign" >> ${outdir}/code/Decontamination_${samplename}.sh
fi

if [[ $step =~ 3 ]]; then
# single sample .R
touch ${outdir}/code/Singlesample_${samplename}.sh
echo "echo ==========start at : \`date\` ==========" > ${outdir}/code/Singlesample_${samplename}.sh
echo "" >> ${outdir}/code/Singlesample_${samplename}.sh
echo "/share/appspace_data/shared_groups/BGI/01.Softwares/03.Soft_ALL/R-4.2.0/bin/Rscript /share/appspace_data/shared_groups/BGI/USERS/bgi_lily/Report/code/SingleSample.R \\
    -f ${outdir}/${samplename}/tmp.sample.info && \\" >> ${outdir}/code/Singlesample_${samplename}.sh
echo "echo ==========end at : `date` ========== && \\" >> ${outdir}/code/Singlesample_${samplename}.sh
echo "echo Still_waters_run_deep 1>&2 && \\" >> ${outdir}/code/Singlesample_${samplename}.sh
echo "echo Still_waters_run_deep > ${outdir}/code/Singlesample_${samplename}.sh.sign" >> ${outdir}/code/Singlesample_${samplename}.sh
fi

if [[ $step =~ 4 ]]; then
# GOKEGG .R
echo "echo ==========start at : \`date\` ==========" > ${outdir}/code/GOKEGG_${samplename}.sh
echo "" >> ${outdir}/code/GOKEGG_${samplename}.sh
echo "/share/appspace_data/shared_groups/BGI/01.Softwares/03.Soft_ALL/R-4.2.0/bin/Rscript /share/appspace_data/shared_groups/BGI/USERS/bgi_lily/Report/code/GOKEGG.R \\
-f ${outdir}/${samplename}/tmp.sample.info && \\" >> ${outdir}/code/GOKEGG_${samplename}.sh
echo "echo ==========end at : `date` ========== && \\" >> ${outdir}/code/GOKEGG_${samplename}.sh
echo "echo Still_waters_run_deep 1>&2 && \\" >> ${outdir}/code/GOKEGG_${samplename}.sh
echo "echo Still_waters_run_deep > ${outdir}/code/GOKEGG_${samplename}.sh.sign" >> ${outdir}/code/GOKEGG_${samplename}.sh
fi


if [[ $step =~ 5 ]]; then
# SingleR .R
echo "echo ==========start at : \`date\` ==========" > ${outdir}/code/SingleR_${samplename}.sh
echo "" >> ${outdir}/code/SingleR_${samplename}.sh
echo "/share/appspace_data/shared_groups/BGI/01.Softwares/03.Soft_ALL/R-4.2.0/bin/Rscript /share/appspace_data/shared_groups/BGI/USERS/bgi_lily/Report/code/SingleR.R \\
-f ${outdir}/${samplename}/tmp.sample.info && \\" >> ${outdir}/code/SingleR_${samplename}.sh
echo "echo ==========end at : `date` ========== && \\" >> ${outdir}/code/SingleR_${samplename}.sh
echo "echo Still_waters_run_deep 1>&2 && \\" >> ${outdir}/code/SingleR_${samplename}.sh
echo "echo Still_waters_run_deep > ${outdir}/code/SingleR_${samplename}.sh.sign" >> ${outdir}/code/SingleR_${samplename}.sh
fi


if [[ $step =~ 6 ]]; then
# Monocle .R
echo "echo ==========start at : \`date\` ==========" > ${outdir}/code/Monocle_${samplename}.sh
echo "" >> ${outdir}/code/Monocle_${samplename}.sh
echo "/share/appspace_data/shared_groups/BGI/01.Softwares/03.Soft_ALL/R-4.2.0/bin/Rscript /share/appspace_data/shared_groups/BGI/USERS/bgi_lily/Report/code/Monocle.R \\
-f ${outdir}/${samplename}/tmp.sample.info && \\" >> ${outdir}/code/Monocle_${samplename}.sh
echo "echo ==========end at : `date` ========== && \\" >> ${outdir}/code/Monocle_${samplename}.sh
echo "echo Still_waters_run_deep 1>&2 && \\" >> ${outdir}/code/Monocle_${samplename}.sh
echo "echo Still_waters_run_deep > ${outdir}/code/Monocle_${samplename}.sh.sign" >> ${outdir}/code/Monocle_${samplename}.sh
fi


if [[ $step =~ 7 ]]; then
# CellChat .R
echo "echo ==========start at : \`date\` ==========" > ${outdir}/code/CellChat_${samplename}.sh
echo "" >> ${outdir}/code/CellChat_${samplename}.sh
echo "/share/appspace_data/shared_groups/BGI/01.Softwares/03.Soft_ALL/R-4.2.0/bin/Rscript /share/appspace_data/shared_groups/BGI/USERS/bgi_lily/Report/code/CellChat.R \\
-f ${outdir}/${samplename}/tmp.sample.info && \\" >> ${outdir}/code/CellChat_${samplename}.sh
echo "echo ==========end at : `date` ========== && \\" >> ${outdir}/code/CellChat_${samplename}.sh
echo "echo Still_waters_run_deep 1>&2 && \\" >> ${outdir}/code/CellChat_${samplename}.sh
echo "echo Still_waters_run_deep > ${outdir}/code/CellChat_${samplename}.sh.sign" >> ${outdir}/code/CellChat_${samplename}.sh
fi


done



# for each sample, make a Dependece.txt
echo "" > ${outdir}/code/scRNA_Dependence.txt
for samplename in `awk -F "\t" 'FNR>1 {print $1}' ${samplefile} | sort -u` ;
do

echo -e "${outdir}/code/Pipelie_plot_${samplename}.sh:60G\t${outdir}/code/Decontamination_${samplename}.sh:60G" >> ${outdir}/code/scRNA_Dependence.txt
echo -e "${outdir}/code/Decontamination_${samplename}.sh:60G\t${outdir}/code/Singlesample_${samplename}.sh:60G" >> ${outdir}/code/scRNA_Dependence.txt
#echo -e "${outdir}/code/Pipelie_plot_${samplename}.sh:60G\t${outdir}/code/Singlesample_${samplename}.sh:60G" >> ${outdir}/code/scRNA_Dependence.txt

echo -e "${outdir}/code/Singlesample_${samplename}.sh:60G\t${outdir}/code/GOKEGG_${samplename}.sh:60G"  >> ${outdir}/code/scRNA_Dependence.txt
echo -e "${outdir}/code/Singlesample_${samplename}.sh:60G\t${outdir}/code/SingleR_${samplename}.sh:60G"  >> ${outdir}/code/scRNA_Dependence.txt
echo -e "${outdir}/code/Singlesample_${samplename}.sh:60G\t${outdir}/code/Monocle_${samplename}.sh:60G"  >> ${outdir}/code/scRNA_Dependence.txt
echo -e "${outdir}/code/Singlesample_${samplename}.sh:60G\t${outdir}/code/CellChat_${samplename}.sh:60G"  >> ${outdir}/code/scRNA_Dependence.txt


done

sed -i '1d' ${outdir}/code/scRNA_Dependence.txt



























