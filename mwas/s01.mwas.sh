rEnv=/groups/umcg-lifelines/tmp01/projects/dag3_fecal_mgs/umcg-dwang/opt/miniforge3/envs/R
regenieEnv=/groups/umcg-lifelines/tmp01/projects/dag3_fecal_mgs/umcg-dwang/opt/miniforge3/envs/regenie
plink=/groups/umcg-tifn/tmp01/users/umcg-dwang/software/plink1.9/plink
plink2=/groups/umcg-tifn/tmp01/users/umcg-dwang/software/plink2/plink2
Rscript=/groups/umcg-lifelines/tmp01/projects/dag3_fecal_mgs/umcg-dwang/opt/miniforge3/envs/R/bin/Rscript
emmax=/groups/umcg-lifelines/tmp01/projects/dag3_fecal_mgs/umcg-dwang/software/emmax-intel64
gcta=/groups/umcg-lifelines/tmp01/projects/dag3_fecal_mgs/umcg-dwang/software/gcta-1.94.1-linux-kernel-3-x86_64/gcta-1.94.1
csvtk=/groups/umcg-lifelines/tmp01/projects/dag3_fecal_mgs/umcg-dwang/opt/miniforge3/envs/R/bin/csvtk
bgenix=/groups/umcg-lifelines/tmp01/projects/dag3_fecal_mgs/umcg-dwang/opt/miniforge3/envs/R/bin/bgenix

wd=/groups/umcg-lifelines/tmp01/projects/dag3_fecal_mgs/umcg-dwang/SNV_MWAS/mwas
data=/groups/umcg-lifelines/tmp01/projects/dag3_fecal_mgs/umcg-dwang/SNV_MWAS/data
bin=/groups/umcg-lifelines/tmp01/projects/dag3_fecal_mgs/umcg-dwang/SNV_MWAS/bin
grmDir=/groups/umcg-lifelines/tmp01/projects/dag3_fecal_mgs/umcg-dwang/SNV_MWAS/popStruct/s02.makeGRM.res
prepareDir=/groups/umcg-lifelines/tmp01/projects/dag3_fecal_mgs/umcg-dwang/SNV_MWAS/prepareMWAS/s01.prepareGenotype.res
jobPre=s01.mwas
phenDataEmmax=$data/phenotype/full_phen.emmax.RData
phenDataGcta=$data/phenotype/full_phen.gcta.RData
phenoDataRegenie=$data/phenotype/full_phen.regenie.tsv

phenInfo=$data/phenotype/phenInfoSumm.tsv
gffFile=/groups/umcg-lifelines/tmp01/projects/dag3_fecal_mgs/umcg-dwang/SNV_MWAS/geneAnno/s02.merge.res/UHGG_909species.nonRegion.gff3
speCohort=$data/speciesList/species.cohort.gwas.list # $wd/input/species.cohort.test.list
sampleCohort=$data/cohortList/sampleCohorts.id.tsv
paraList=$wd/input/mwasPara.tsv # $wd/input/mwasPara.tsv mwasPara.test.tsv
speInfo=$data/info/GT_Pro.909species.info.v2.0.tsv

mkdir -p $wd/$jobPre.sbatch
mkdir -p $wd/$jobPre.res

cat $speCohort | while read line0
do
        IFS=$'\t' read -r -a array0 <<< "$line0"
        cohort=${array0[1]}
        spe=${array0[0]}

        mkdir -p $wd/$jobPre.sbatch/$cohort
        oo="$wd/$jobPre.sbatch/$cohort/$jobPre.$cohort.$spe.sh"
        if [ -f $oo ]; then
                rm $oo
        fi

        echo "#!/bin/bash" >> $oo
        echo "#SBATCH --job-name=$jobPre.$cohort.$spe" >> $oo
        echo "#SBATCH --error=$jobPre.$cohort.$spe.err" >> $oo
        echo "#SBATCH --output=$jobPre.$cohort.$spe.out" >> $oo
        if [ $cohort == 'dmp' ]; then
                echo "#SBATCH --mem=20gb" >> $oo
                echo "#SBATCH --time=48:00:00" >> $oo
        else
                echo "#SBATCH --mem=5gb" >> $oo
                echo "#SBATCH --time=20:00:00" >> $oo
        fi

        echo "#SBATCH --cpus-per-task=1" >> $oo
        echo "#SBATCH --constraint=\"tmp01\"" >> $oo
        echo "#SBATCH --export=NONE" >> $oo
        echo "#SBATCH --get-user-env=L" >> $oo
        
        echo "module load Anaconda3/2024.02-1" >> $oo
        echo "source activate $rEnv" >> $oo
        echo "module load BCFtools/1.17-GCCcore-11.3.0" >> $oo

        echo "echo Species $spe started on \`date\`" >> $oo
        echo "mkdir -p $wd/$jobPre.res/$cohort" >> $oo
        echo "mkdir -p $wd/$jobPre.res/$cohort/$spe" >> $oo
        echo "awk '{if(\$1==$spe){print \$0}}' $gffFile > $wd/$jobPre.res/$cohort/$spe/$spe.gff3" >> $oo
        

        cat $paraList | grep $cohort | grep $spe | while read line1
        do
                IFS=$'\t' read -r -a array0 <<< "$line0"
                IFS=$'\t' read -r -a array1 <<< "$line1"
                cohort=${array1[0]}
                phen=${array1[1]}
                spe=${array1[2]} 
                covar=${array1[3]}
                qcovar=${array1[4]}
                regeniePar=${array1[5]}
                covarColList=${array1[6]}
                
                #               >>>>>>>>>> EMMAX <<<<<<<<<<
                if [ ! -f $wd/$jobPre.res/$cohort/$spe/$phen/EMMAX/$cohort.$spe.$phen.EMMAX.manhattan.qq.pdf ]; then
                echo "echo MWAS-EMMAX on $phen, started on \`date\`" >> $oo
                echo "mkdir -p $wd/$jobPre.res/$cohort/$spe/$phen" >> $oo
                echo "mkdir -p $wd/$jobPre.res/$cohort/$spe/$phen/EMMAX" >> $oo
                
                #               >> Prepare inputs for EMMAX <<
                echo "$Rscript $bin/prepareEmmaxInput.v4.0.R $prepareDir/$cohort/$spe/$cohort.$spe.oneStrain.sample.list $prepareDir/$cohort/$spe/MAF.$spe.tsv $grmDir/$spe/$spe.grm.id $phenDataEmmax $phenInfo 0.9 $phen $qcovar $covar $wd/$jobPre.res/$cohort/$spe/$phen/EMMAX $cohort.$spe.$phen.EMMAX" >> $oo
                
                #              >> Extract intersection sample genotypes <<
                echo "$plink2 --allow-extra-chr --bfile $prepareDir/$cohort/$spe/$cohort.$spe.geno0.9.maf0.05 --keep $wd/$jobPre.res/$cohort/$spe/$phen/EMMAX/$cohort.$spe.$phen.EMMAX.intersect.sample.keep --make-bed --out $wd/$jobPre.res/$cohort/$spe/$phen/EMMAX/$cohort.$spe.$phen.EMMAX.geno0.9.maf0.05.inter" >> $oo
                
                #               >> Genotype summary statistics <<
                echo "$plink2 --allow-extra-chr --bfile $wd/$jobPre.res/$cohort/$spe/$phen/EMMAX/$cohort.$spe.$phen.EMMAX.geno0.9.maf0.05.inter --geno-counts 'cols=ref,alt,missing,nobs' --out $wd/$jobPre.res/$cohort/$spe/$phen/EMMAX/$cohort.$spe.$phen.EMMAX.geno0.9.maf0.05.inter" >> $oo
                echo "$plink2 --allow-extra-chr --bfile $wd/$jobPre.res/$cohort/$spe/$phen/EMMAX/$cohort.$spe.$phen.EMMAX.geno0.9.maf0.05.inter --freq 'cols=ref,alt,reffreq,altfreq' --out $wd/$jobPre.res/$cohort/$spe/$phen/EMMAX/$cohort.$spe.$phen.EMMAX.geno0.9.maf0.05.inter" >> $oo
                
                #               >> Run EMMAX <<
                echo "$emmax -d 10 -t $prepareDir/$cohort/$spe/EMMAX/$cohort.$spe.geno0.9.maf0.05 -p $wd/$jobPre.res/$cohort/$spe/$phen/EMMAX/$cohort.$spe.$phen.EMMAX.phen.tsv -c $wd/$jobPre.res/$cohort/$spe/$phen/EMMAX/$cohort.$spe.$phen.EMMAX.covar.tsv -k $prepareDir/$cohort/$spe/$cohort.$spe.kinf -o $wd/$jobPre.res/$cohort/$spe/$phen/EMMAX/$cohort.$spe.$phen.EMMAX -Z" >> $oo
                
                #               >> Reformat EMMAX results, summary MWAS result and visualization <<
                echo "$Rscript $bin/mwasSummFigEmmax.v4.0.R $speInfo $cohort $spe $phen $wd/$jobPre.res/$cohort/$spe/$phen/EMMAX/$cohort.$spe.$phen.EMMAX.ps $wd/$jobPre.res/$cohort/$spe/$phen/EMMAX/$cohort.$spe.$phen.EMMAX.geno0.9.maf0.05.inter.gcount $wd/$jobPre.res/$cohort/$spe/$phen/EMMAX/$cohort.$spe.$phen.EMMAX.geno0.9.maf0.05.inter.afreq $prepareDir/$cohort/$spe/anno.$spe.tsv $wd/$jobPre.res/$cohort/$spe/$spe.gff3 $wd/$jobPre.res/$cohort/$spe/$phen/EMMAX $cohort.$spe.$phen.EMMAX" >> $oo
                
                #               >> Clean intermediate files <<
                echo "rm $wd/$jobPre.res/$cohort/$spe/$phen/EMMAX/$cohort.$spe.$phen.EMMAX.phen.tsv $wd/$jobPre.res/$cohort/$spe/$phen/EMMAX/$cohort.$spe.$phen.EMMAX.covar.tsv" >> $oo
                echo "echo MWAS-EMMAX on $phen, finished on \`date\`" >> $oo
                fi
                
                #               >>>>>>>>>> GCTA-fastGWA <<<<<<<<<<
                if [ ! -f $wd/$jobPre.res/$cohort/$spe/$phen/GCTA/$cohort.$spe.$phen.GCTA.manhattan.qq.pdf ]; then
                echo "echo MWAS-GCTA on $phen, started on \`date\`" >> $oo
                echo "mkdir -p $wd/$jobPre.res/$cohort/$spe/$phen" >> $oo
                echo "mkdir -p $wd/$jobPre.res/$cohort/$spe/$phen/GCTA" >> $oo
                
                #               >> Prepare inputs for GCTA-fastGWA <<
                echo "$Rscript $bin/prepareGctaInput.v4.0.R $prepareDir/$cohort/$spe/$cohort.$spe.oneStrain.sample.list $prepareDir/$cohort/$spe/MAF.$spe.tsv $grmDir/$spe/$spe.grm.id $phenDataGcta $phenInfo 0.9 $phen $qcovar $covar $wd/$jobPre.res/$cohort/$spe/$phen/GCTA $cohort.$spe.$phen.GCTA" >> $oo
                
                #                >> Run GCTA-fastGWA <<
                if [ $phen == 'Sex' ]; then covarOption=""; else covarOption="--covar $wd/$jobPre.res/$cohort/$spe/$phen/GCTA/$cohort.$spe.$phen.GCTA.covar.tsv"; fi
                echo "$gcta --bgen $prepareDir/$cohort/$spe/GCTA/$cohort.$spe.geno0.9.maf0.05.bgen --sample $prepareDir/$cohort/$spe/GCTA/$cohort.$spe.geno0.9.maf0.05.sample --grm-sparse $grmDir/$spe/$spe --fastGWA-mlm --pheno $wd/$jobPre.res/$cohort/$spe/$phen/GCTA/$cohort.$spe.$phen.GCTA.phen.tsv --qcovar $wd/$jobPre.res/$cohort/$spe/$phen/GCTA/$cohort.$spe.$phen.GCTA.qcovar.tsv $covarOption --out $wd/$jobPre.res/$cohort/$spe/$phen/GCTA/$cohort.$spe.$phen.GCTA --nofilter --est-vg HE" >> $oo
                
                #                >> Reformat GCTA-fastGWA results, summary MWAS result and visualization <<
                echo "$Rscript $bin/mwasSummFigGcta.v4.0.R $speInfo $cohort $spe $phen $wd/$jobPre.res/$cohort/$spe/$phen/GCTA/$cohort.$spe.$phen.GCTA.fastGWA $wd/$jobPre.res/$cohort/$spe/$phen/EMMAX/$cohort.$spe.$phen.EMMAX.geno0.9.maf0.05.inter.gcount $wd/$jobPre.res/$cohort/$spe/$phen/EMMAX/$cohort.$spe.$phen.EMMAX.geno0.9.maf0.05.inter.afreq $prepareDir/$cohort/$spe/anno.$spe.tsv $wd/$jobPre.res/$cohort/$spe/$spe.gff3 $wd/$jobPre.res/$cohort/$spe/$phen/GCTA $cohort.$spe.$phen.GCTA" >> $oo
                
                #                >> Clean intermediate files <<
                echo "rm $wd/$jobPre.res/$cohort/$spe/$phen/GCTA/$cohort.$spe.$phen.GCTA.phen.tsv $wd/$jobPre.res/$cohort/$spe/$phen/GCTA/$cohort.$spe.$phen.GCTA.covar.tsv $wd/$jobPre.res/$cohort/$spe/$phen/GCTA/$cohort.$spe.$phen.GCTA.qcovar.tsv $wd/$jobPre.res/$cohort/$spe/$phen/EMMAX/$cohort.$spe.$phen.EMMAX.geno0.9.maf0.05.inter.*" >> $oo
                echo "echo MWAS-GCTA on $phen, finished on \`date\`" >> $oo
                fi
                
                #               >>>>>>>>>> Regenie <<<<<<<<<<
                if [ ! -f $wd/$jobPre.res/$cohort/$spe/$phen/GCTA/$cohort.$spe.$phen.Regenie.manhattan.qq.pdf ]; then
                echo "echo MWAS-GCTA on $phen, started on \`date\`" >> $oo
                echo "mkdir -p $wd/$jobPre.res/$cohort/$spe/$phen" >> $oo
                echo "mkdir -p $wd/$jobPre.res/$cohort/$spe/$phen/Regenie" >> $oo
                
                #               >> Prepare inputs for Regenie <<
                echo "column_list=\"FID,IID,$phen,$covarColList\";awk -F'\t' -v cols=\"\$column_list\" 'BEGIN {OFS=\"\t\"; split(cols, selected_cols, \",\")} NR == 1 {for (i = 1; i <= NF; i++) header[\$i] = i; for (j = 1; j <= length(selected_cols); j++) if (selected_cols[j] in header) extract_idx[j] = header[selected_cols[j]]; for (j = 1; j <= length(selected_cols); j++) printf \"%s%s\", (j > 1 ? OFS : \"\"), selected_cols[j]; print \"\"; next} {for (j = 1; j <= length(extract_idx); j++) printf \"%s%s\", (j > 1 ? OFS : \"\"), \$extract_idx[j]; print \"\"}' $phenoDataRegenie > $wd/$jobPre.res/$cohort/$spe/$phen/Regenie/$phen.phen.tsv" >> $oo

                #                >> Run Regenie <<
                echo "conda activate $regenieEnv" >> $oo
                echo "regenie --step 1 --bed $prepareDir/$cohort/$spe/Regenie/$cohort.$spe.geno0.9.maf0.05.regenie --phenoFile $wd/$jobPre.res/$cohort/$spe/$phen/Regenie/$phen.phen.tsv --phenoColList $phen $regeniePar --covarFile $wd/$jobPre.res/$cohort/$spe/$phen/Regenie/$phen.phen.tsv --covarColList $covarColList --bsize 200 --print-prs --write-samples --print-pheno --threads 1 --out $wd/$jobPre.res/$cohort/$spe/$phen/Regenie/$cohort.$spe.$phen" >> $oo
                echo "regenie --step 2 --bed $prepareDir/$cohort/$spe/Regenie/$cohort.$spe.geno0.9.maf0.05.regenie --phenoFile $wd/$jobPre.res/$cohort/$spe/$phen/Regenie/$phen.phen.tsv --phenoColList $phen $regeniePar --covarFile $wd/$jobPre.res/$cohort/$spe/$phen/Regenie/$phen.phen.tsv --covarColList $covarColList --bsize 200 --firth --approx --firth-se --pThresh 0.05 --use-prs --write-samples --pred $wd/$jobPre.res/$cohort/$spe/$phen/Regenie/$cohort.$spe.${phen}_prs.list --out $wd/$jobPre.res/$cohort/$spe/$phen/Regenie/$cohort.$spe.$phen" >> $oo
                
                #                >> Reformat Regenie results, summary MWAS result and visualization <<
                echo "conda activate $rEnv" >> $oo
                echo "$Rscript $bin/mwasSummFigRegenie.v1.0.R $speInfo $cohort $spe $phen $wd/$jobPre.res/$cohort/$spe/$phen/Regenie/$cohort.$spe.${phen}_${phen}.regenie $wd/$jobPre.res/$cohort/$spe/$phen/Regenie/$cohort.$spe.${phen}_${phen}.regenie.ids $wd/$jobPre.res/$cohort/$spe/$phen/Regenie/$cohort.$spe.${phen}_1.prs $sampleCohort $prepareDir/$cohort/$spe/anno.$spe.tsv $wd/$jobPre.res/$cohort/$spe/$spe.gff3 $wd/$jobPre.res/$cohort/$spe/$phen/Regenie $cohort.$spe.$phen.Regenie" >> $oo # ?
                
                #                >> Clean intermediate files <<
                echo "rm $wd/$jobPre.res/$cohort/$spe/$phen/Regenie/*loco $wd/$jobPre.res/$cohort/$spe/$phen/Regenie/*list $wd/$jobPre.res/$cohort/$spe/$phen/Regenie/*.phen.tsv" >> $oo # ?
                echo "echo Regenie on $phen, finished on \`date\`" >> $oo
                fi             
        done
        
        #                >> Clean intermediate files <<
        echo "rm $wd/$jobPre.res/$cohort/$spe/$spe.gff3" >> $oo
done
