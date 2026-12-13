../../vgan_dev/bin/vgan keelime -fq1 Marmota_baibacinaHigh_fin_7500.fq.gz --dbprefix Xerinae -p NC_018367.1_Marmota_himalayana_mitochondrion__complete_genome -o keemarmex7500 --deam5p ../../vgan_dev/share/damageProfiles/dhigh5p.prof --deam3p ../../vgan_dev/share/damageProfiles/dhigh3p.prof -uR 
../../vgan_dev/bin/vgan keelime -fq1 Marmota_baibacinaHigh_fin_2500.fq.gz --dbprefix Xerinae -p NC_018367.1_Marmota_himalayana_mitochondrion__complete_genome -o keemarmex2500 --deam5p ../../vgan_dev/share/damageProfiles/dhigh5p.prof --deam3p ../../vgan_dev/share/damageProfiles/dhigh3p.prof -uR
../../vgan_dev/bin/vgan keelime -fq1 Marmota_baibacinaHigh_fin_5000.fq.gz --dbprefix Xerinae -p NC_018367.1_Marmota_himalayana_mitochondrion__complete_genome -o keemarmex5000 --deam5p ../../vgan_dev/share/damageProfiles/dhigh5p.prof --deam3p ../../vgan_dev/share/damageProfiles/dhigh3p.prof -uR
../../vgan_dev/bin/vgan keelime -fq1 Marmota_baibacinaHigh_fin_1000.fq.gz --dbprefix Xerinae -p NC_018367.1_Marmota_himalayana_mitochondrion__complete_genome -o keemarmex1000 --deam5p ../../vgan_dev/share/damageProfiles/dhigh5p.prof --deam3p ../../vgan_dev/share/damageProfiles/dhigh3p.prof -uR
../../vgan_dev/bin/vgan keelime -fq1 Marmota_baibacinaHigh_fin_10000.fq.gz --dbprefix Xerinae -p NC_018367.1_Marmota_himalayana_mitochondrion__complete_genome -o keemarmex10000 --deam5p ../../vgan_dev/share/damageProfiles/dhigh5p.prof --deam3p ../../vgan_dev/share/damageProfiles/dhigh3p.prof

gunzip keemarmex*Consensus.fa.gz


