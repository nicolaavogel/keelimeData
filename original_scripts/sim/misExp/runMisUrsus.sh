../../vgan_dev/bin/vgan keelime -fq1 CaveBearHigh_fin_7500.fq.gz --dbprefix UrsidaeWOcave -p NC_003427.1_Ursus_arctos_mitochondrion_complete_genome -o keeUrsMis7500 --deam5p ../../vgan_dev/share/damageProfiles/dhigh5p.prof --deam3p ../../vgan_dev/share/damageProfiles/dhigh3p.prof -uR
../../vgan_dev/bin/vgan keelime -fq1 CaveBearHigh_fin_2500.fq.gz --dbprefix UrsidaeWOcave -p NC_003427.1_Ursus_arctos_mitochondrion_complete_genome -o keeUrsMis2500 --deam5p ../../vgan_dev/share/damageProfiles/dhigh5p.prof --deam3p ../../vgan_dev/share/damageProfiles/dhigh3p.prof -uR
../../vgan_dev/bin/vgan keelime -fq1 CaveBearHigh_fin_10000.fq.gz --dbprefix UrsidaeWOcave -p NC_003427.1_Ursus_arctos_mitochondrion_complete_genome -o keeUrsMis10000 --deam5p ../../vgan_dev/share/damageProfiles/dhigh5p.prof --deam3p ../../vgan_dev/share/damageProfiles/dhigh3p.prof -uR
../../vgan_dev/bin/vgan keelime -fq1 CaveBearHigh_fin_1000.fq.gz --dbprefix UrsidaeWOcave -p NC_003427.1_Ursus_arctos_mitochondrion_complete_genome -o keeUrsMis1000 --deam5p ../../vgan_dev/share/damageProfiles/dhigh5p.prof --deam3p ../../vgan_dev/share/damageProfiles/dhigh3p.prof -uR
../../vgan_dev/bin/vgan keelime -fq1 CaveBearHigh_fin_5000.fq.gz --dbprefix UrsidaeWOcave -p NC_003427.1_Ursus_arctos_mitochondrion_complete_genome -o keeUrsMis5000 --deam5p ../../vgan_dev/share/damageProfiles/dhigh5p.prof --deam3p ../../vgan_dev/share/damageProfiles/dhigh3p.prof -uR


gunzip keeUrsMis*Consensus.fa.gz 

#./processkeelime keeUrsMisList
