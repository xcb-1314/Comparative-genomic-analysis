gffread anni.gff -g anni.fna -x anni.cds.fa -y anni.pro.fa
gffread caur.gff -g caur.fna -x caur.cds.fa -y caur.pro.fa
...
nohup orthofinder -f pro.all/ -M msa -S diamond -t 12 &

mafft.sh :  for i in OG{0001170..0004770}.fa;                
                do mafft --auto ${i} > mafft_${i}.fa;
                done
trimal.sh : for file in OG*.out.fa;
                do trimal -automated1 -in "$file" -out "$file.trimal.fa";            
                done

awk '/^>/ {split($0, a, " "); file = substr(a[1], 2, 40) ".fa"; next} {print > file}' OG*.fasta 

./anni.fa.sh ~/data/11pro.all/pro.all/pro/single_Copy_Orthologue_Sequences/og.all/anni/
seqkit concat anni_fasta/A.nigrocauda.*.fa  >  anni.single_copy.pro_msa.fa
sed -i 's#\r##'  Orthogroups.tsv 

awk  '{if(NR==1){f=NF}; if( $0 !~ /,/ && NF==f ){print $0}}' Orthogroups.tsv > single_copy.txt
awk  '{if(NR==1){ n=split($0,A, "\t")} else { for(i=2; i<= n; i++){  printf A[i]"_"$i"\t" }; printf "\n" } }' single_copy.txt |sed 's/\s\+$//' > single_copy.txt.renamed
sed 's/>/>omac_/g' omac.pro.fa > omac.pro1.fa       sed 's/>/>omac_/g' omac.cds.fa > omac.cds1.fa
cat *.pro.fa >all.pro.fa   cat *.cds.fa >all.cds.fa

ParaAT
perl ~/bin/ParaAT.pl -h single_copy.txt.renamed -a all.pro.fa  -n all.cds.fa  -o aln_out -p 12 -format fasta -m muscle -verbose

raxml-ng --all --msa single_copy.pro_msa.fa --msa-format FASTA  --model LG+G8+F --prefix raxml.pro --threads 12 --seed RANDOM  --bs-trees 100 --tree pars{25},rand{25} 

iqtree2 -s single_copy.pro_msa.fa -m MFP -B 1000  --bnni -T 12 --prefix  iqtree2.pep

gff3_file_to_proteins.pl  --gff3  anni.gff3 --fasta  anni.fa  --seqType CDS >anni.cds.fa   --seqType prot >anni.pep.fa

sed 's/>[^ ]*/>anni/' anni.cds.fa > anni.cds                   cat *.cds > all.cds.fa
sed 's/>/>omac_/g' omac.pro.fa > omac.pro1.fa          sed 's/>/>omac_/g' omac.cds.fa > omac.cds1.fa

clustalo.sh
  for file in *.cds; do
  filename="${file%.*}"
  clustalo -i "$file" -o "${filename}_aligned.fa"
  done

awk.sh
#!/bin/bash
for file in *_aligned.fa; do
    base="${file%_aligned.fa}"
    awk '/^>/ {split($0, a, "_"); print a[1]; next} {print}' "$file" > "${base}_aligned.fa.renamed"
done

for f in /ifs1/User/xuchengbin/data/11pro.all/pro.all/pro/gene/anni.pro/aln_out/*_aligned.fa.renamed;do 
trimal  -in $f -out $f.phy  -phylip_paml -automated1
done

for f in single_copy_pep.msa;do 
trimal  -in $f -out $f.phy  -phylip_paml -automated1
done

cat *_aligned.fa.phy >input.phy        

echo "11 1 (D.rerio,(A.nigrocauda,(H.molitrix,((C.alburnus,(C.idella,(M.amblycephala,O.macrolepis))),(M.piceus,(C.carpio,(H.nobilis,C.auratus))'>0.22<0.3')))))'>0.86<0.94';" > input.tree
nohup mcmctree mcmctree.ct1 >run1.o &


sed -i 's#\r##'  Orthogroups.GeneCount.tsv 
sed 's/[a-zA-Z0-9]\+$//' Orthogroups.GeneCount.tsv | awk '{print $1"\t"$0}'  |sed 's/Orthogroup/Desc/'  > Orthogroups.GeneCount.cafe.tsv
cat FigTree.tre  | sed  's/\[[^]]\+\]//g'| awk -F "=" '/UTREE/{print $2} '  > tmp.tree.nwk
sed  -e 's/:/\n:/g' -e 's/\([),]\)/\n\1/g'  tmp.tree.nwk  |awk '{if($1~/:$/){printf ":"100*$2} else {printf $0}}' |sed 's/\s\+//g' > cafe_formated.nwk

python3  clade_and_size_filter.py -i  Orthogroups.GeneCount.cafe.tsv -o  Orthogroups.GeneCount.cafe.filtered.tsv -s
cafe5  --infile  Orthogroups.GeneCount.cafe.filtered.tsv --tree cafe_formated.nwk --output_prefix  cafe_result  --cores 20     -p --pvalue 0.05 &>base.log
cafe5  --infile  orthogroups.GeneCount.cafe.filtered.tsv --tree cafe_formated.nwk --output_prefix  cafe_result2  --cores 20  -k 2  -p --pvalue 0.05 &>base.log

查看k2，k3，k4, k5，等不同的结果文件Gamma_results.txt文件中的第一行信息，Model Gamma Final Likelihood (-lnL)值，挑选最大的为最优结果。
find ./ -name Gamma_results.txt |xargs grep "Model Gamma Final Likelihood"

cp C.auratus.pro  C.auratus.gff  C.auratus.fna / H.nobilis.pro  H.nobilis.gff  H.nobilis.fna 
sed 's/^>/>C.auratus|/'  C.auratus.pro  > C.auratus_species.pep.fasta
sed 's/^>/>H.nobilis|/'  H.nobilis.pro > H.nobilis_species.pep.fasta

cat  C.auratus_species.pep.fasta H.nobilis_species.pep.fasta > C.auratus_vs_H.nobilis.all.pep.fasta
makeblastdb -in  C_auratus_VS_H_nobilis.all.pep.fasta -dbtype prot
blastp -query  C_auratus_VS_H_nobilis.all.pep.fasta \
   -db C_auratus_VS_H_nobilis.all.pep.fasta \
   -out C_auratus_VS_H_nobilis.all_blast_out.tsv  \
   -outfmt 6  -evalue 1e-5  -max_target_seqs 5  -num_threads 20

awk '$1~"M_usitatus" && $2~"M_usitatus"{print}' M_usitatus_vs_M_usitatus11.all_blast_out.tsv  >M.M_usitatus11.blast
awk '$1~"M_usitatus11" && $2~"M_usitatus11"{print}' M_usitatus_vs_M_usitatus11.all_blast_out.tsv  >M_usitatus11.M_usitatus11.blast
awk '$1~"C.carpio" && $2~"M.piceus"{print}' C.carpio_vs_M.piceus.all_blast_out.tsv  >C_carpio.M_piceus.blast
awk '$1~"M.piceus" && $2~"C.carpio"{print}' C.carpio_vs_M.piceuss.all_blast_out.tsv  >>C_carpio.M_piceus.blast

grep -i "^chr[0-9]" H_nobilis.gff | awk -F '\t|;' '$3=="mRNA"{print $1"\t"$9"\t"$4"\t"$5}' | sed 's/ID=/H_nobilis|/' > H_nobilis.fa.gff
grep -i  "^NC_[0-9]" C_auratus.gff| awk -F '\t|;' '$3=="mRNA" {print $1"\t"$9"\t"$4"\t"$5}' | sed 's/ID=/C_auratus|/' > C_auratus.fa.gff
grep -i "^scaffold[0-9]" M.piceus.gff | awk -F '\t|;' '$3=="gene"{print $1"\t"$9"\t"$4"\t"$5}' | sed 's/ID=/M.piceus|/' > M.piceus.fa.gff
grep -i  "^NC_[0-9]" C_carpio.gff| awk -F '\t|;' '$3=="mRNA" {print $1"\t"$9"\t"$4"\t"$5}' | sed 's/ID=/C_carpio|/' > C_carpio.fa.gff

cat C_auratus.fa.gff H_nobilis.fa.gff > C_auratus.H_nobilis.gff      MCScanX C_auratus.H_nobilis -g -3 -e 1e-5
cat C.carpio.fa.gff M.piceus.fa.gff  > C_carpio.M_piceus.gff    MCScanX C_carpio.M_piceus -g -3 -e 1e-5

nohup python3.10 codeml_branch_site_model.ctl > output.log 2>&1 & 
mkdir merged_aligned
for dir in *_aligned.fa.renamed; do
    cp -n "$dir"/* merged_aligned/ 2>/dev/null
done                                                               

awk -F'\t' 'NR==1; $7 == "Evidence of positive selection" {print $0}'alte_anni_aligned.fa.renamed_results_summary.tsv > anni_alte.tsv                                                
awk -F'\t' 'NR==1; $7 == "Evidence of positive selection" {print $0}'_aligned.fa.renamed_results_summary.tsv > anni_alte.tsv
