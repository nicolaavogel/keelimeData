../../vgan_dev/bin/vgan keelime -fq1 MammutAmerHigh_fin_1000.fq.gz --dbprefix ProboscideaWOmasto -p NC_005129.2_Elephas_maximus_mitochondrion_complete_genome -o keemisMasto1000 --deam5p ../../vgan_dev/share/damageProfiles/dhigh5p.prof --deam3p ../../vgan_dev/share/damageProfiles/dhigh3p.prof -uR
../../vgan_dev/bin/vgan keelime -fq1 MammutAmerHigh_fin_10000.fq.gz --dbprefix ProboscideaWOmasto -p NC_005129.2_Elephas_maximus_mitochondrion_complete_genome -o keemisMasto10000 --deam5p ../../vgan_dev/share/damageProfiles/dhigh5p.prof --deam3p ../../vgan_dev/share/damageProfiles/dhigh3p.prof -uR
../../vgan_dev/bin/vgan keelime -fq1 MammutAmerHigh_fin_5000.fq.gz --dbprefix ProboscideaWOmasto -p NC_005129.2_Elephas_maximus_mitochondrion_complete_genome -o keemisMasto5000 --deam5p ../../vgan_dev/share/damageProfiles/dhigh5p.prof --deam3p ../../vgan_dev/share/damageProfiles/dhigh3p.prof -uR
../../vgan_dev/bin/vgan keelime -fq1 MammutAmerHigh_fin_7500.fq.gz --dbprefix ProboscideaWOmasto -p NC_005129.2_Elephas_maximus_mitochondrion_complete_genome -o keemisMasto7500 --deam5p ../../vgan_dev/share/damageProfiles/dhigh5p.prof --deam3p ../../vgan_dev/share/damageProfiles/dhigh3p.prof -uR
../../vgan_dev/bin/vgan keelime -fq1 MammutAmerHigh_fin_2500.fq.gz --dbprefix ProboscideaWOmasto -p NC_005129.2_Elephas_maximus_mitochondrion_complete_genome -o keemisMasto2500 --deam5p ../../vgan_dev/share/damageProfiles/dhigh5p.prof --deam3p ../../vgan_dev/share/damageProfiles/dhigh3p.prof -uR

gunzip keemisMasto*Consensus.fa.gz 

#./processkeelime keeUrsMisList
