from serial import *
from tests import *
def dose():
    cs=[]
    for fmt in ['vcf','sav']:
        for name,model,opts in [('gt','b',dict(vcfField='GT')),('ds','q',{}),('imp','b',dict(is_imputed_data=T,max_MAC_for_ER=0)),('mean','b',dict(max_MAC_for_ER=0,impute_method='mean',is_Firth_beta=T,pCutoffforFirth=1)),('minor','q',dict(impute_method='minor',is_imputed_data=T)),('sparse','bv',dict(is_fastTest=T,SPAcutoff=2,max_MAC_for_ER=0)),('exact','b',dict(is_imputed_data=T)),('adj','b',dict(is_noadjCov=T,max_MAC_for_ER=0)),('cut','q',dict(is_imputed_data=T,dosage_zerod_cutoff=0.25,dosage_zerod_MAC_cutoff=21)),('med','b',dict(is_imputed_data=T,dosage_zerod_cutoff=0.27,max_MAC_for_ER=2))]:
            cs.append(test('J'+fmt+name,model,fmt,'dose',**opts))
    return cs
if __name__=='__main__':
    for c in dose(): serial_one(c,'ref',0)
