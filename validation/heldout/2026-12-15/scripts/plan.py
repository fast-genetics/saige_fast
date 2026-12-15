from tests import *
def initial():
    cases=calibration()
    put=cases.append
    for m in ('q','b'):
        for fmt in fmts:
            put(test('A'+m+fmt,m,fmt))
            put(test('L'+m+fmt,m+'l',fmt,markers_per_chunk=1000))
            put(test('S'+m+fmt,m+'s',fmt))
            put(test('V'+m+fmt,m+'v',fmt,is_fastTest=T,is_noadjCov=T))
            put(test('C'+m+fmt,m,fmt,condition=c2,weights_for_condition='0.8,1.2',SPAcutoff=5,max_MAC_for_ER=0,is_Firth_beta=T))
        put(test('P'+m,m+'p','bed','public'))
        put(test('P'+m+'rev',m+'p','bed','public',AlleleOrder='ref-first',is_output_moreDetails=T))
        put(test('P'+m+'cond',m+'p','bed','public',condition='rs2207321,rs2207322',SPAcutoff=8))
    for fmt in ('bed','bgen','pgen','vcf','sav'):
        for sel,k in [('subset','idstoIncludeFile'),('backwards','idstoIncludeFile'),('zero','idstoIncludeFile'),('ranges','rangestoIncludeFile')]:
            put(test('I'+fmt+sel,'q',fmt,**{k:'in/'+sel}))
    for p in ('dupsample','repeat','short','weird'):
        put(test('H'+p,'q','bed',p))
    for fmt in ['vcf','sav']:put(test('Hcut'+fmt,'b',fmt,'cut',vcfField='GT'))
    put(test('Hcat','category',cateVarRatioMinMACVecExclude='10,125.5',cateVarRatioMaxMACVecInclude='125.5'))
    put(test('Hvr',varianceRatioFile='in/onecol'))
    put(test('Hnr',varianceRatioFile=None))
    put(test('Hempty',minMAC=350))
    put(test('Hdefaults','defaults',LOCO=None))
    put(test('Hsignal','signal'))
    put(test('Hcutgrm','qv',sparseGRMFile='in/cut.mtx'))
    put(test('Hdupgrm','qv',sparseGRMSampleIDFile='in/dupid'))
    put(test('Hmissing','q',GMMATmodelFile='in/no-such-model'))
    put(test('Hbadallele','b','pgen',AlleleOrder=None))
    put(test('Hbadcond','b',condition='missing'))
    put(test('Hdupcond','q',condition=c1+','+c1))
    put(test('Hmanycond','q',condition=','.join(ids[1:26])))
    put(test('Hbadweight','b',condition=c2,weights_for_condition='1,2,3'))
    put(test('Hflipcond','q','sav',condition=ids[12]+','+ids[4]))
    put(test('Hfirth','b','bed','mini',is_Firth_beta=T,pCutoffforFirth=1,is_output_moreDetails=T))
    for key,v in dict(minMAF=0.51,minMAC=0,minInfo=1.5,maxMissing=-0.1,SPAcutoff=0.4,dosage_zerod_cutoff=0.6,dosage_zerod_MAC_cutoff=101,markers_per_chunk=999,max_MAC_for_ER=-1).items():
        put(test('E'+key,**{key:v}))
    for key,v in dict(minMAF=0.004,minMAC=5,minInfo=0.8,maxMissing=0.014,SPAcutoff=1.25,dosage_zerod_cutoff=0.11,dosage_zerod_MAC_cutoff=40,markers_per_chunk=1000,max_MAC_for_ER=10,AlleleOrder='ref-first',is_imputed_data=T,impute_method='mean',is_output_moreDetails=T,is_Firth_beta=T,pCutoffforFirth=0.6,is_fastTest=T,is_noadjCov=T,condition=c1,relatednessCutoff=0.1,is_overwrite_output=T).items():
        put(test('X'+key,'b',**{key:v}))
    put(test('Xgt','b','vcf',vcfField='GT'))
    put(test('Xsample','q','bgen',sampleFile='in/scan.sample'))
    return cases
def sets():
    a=[]
    def reg(n,m='q',fmt='bed',burden=False,**kw):
        o=dict(group)
        if burden:o.update({'r.corr':1})
        o.update(kw)
        a.append(test(n,m,fmt,**o))
    for m in ('q','b'):
        for b in (True,False):
            k=m+('B' if b else 'O')
            reg('D'+k,m,'bed',b,groupFile='in/gr',annotation_in_groupTest=None,maxMAF_in_groupTest=None,is_output_markerList_in_groupTest=None)
            reg('U'+k,m+'v','bed',b,is_fastTest=T,is_single_in_groupTest=T,is_Firth_beta=T,pCutoffforFirth=0.25)
            reg('W'+k,m,'bed',b,condition=c2,groupFile='in/wg',weights_for_condition='0.4,1.3',is_single_in_groupTest=T,SPAcutoff=4)
            reg('F'+k,m+'s','bed',b,condition=c1,SPAcutoff=5,max_MAC_for_ER=0,is_Firth_beta=T,pCutoffforFirth=0.1)
            for fmt in ('vcf','sav','pgen','bgen'):
                reg('G'+k+fmt,m,fmt,b,condition=c1 if fmt!='bgen' else None,SPAcutoff=5,is_single_in_groupTest=T,groups_per_chunk=2)
    single={'minGroupMAC_in_BurdenTest':12,'groups_per_chunk':2,'maxMAC_in_groupTest':'5,15','MACCutoff_to_CollapseUltraRare':3,'weights.beta':'1,4','markers_per_chunk_in_groupTest':10,'is_single_in_groupTest':T,'is_no_weight_in_groupTest':T,'is_output_markerList_in_groupTest':F}
    for key,val in single.items():reg('Z'+key,'b','bed',True,**{key:val})
    r=random.Random(411927)
    for j in range(36):
        opt=dict(r.sample(list(single.items()),r.randrange(2,6)))
        opt.update(maxMAF_in_groupTest=r.choice(['0.025','0.1','0.005,0.04']),annotation_in_groupTest=r.choice(['miss;stop','stop','miss,miss;stop']),groupFile=r.choice(['in/gr','in/wg']),SPAcutoff=r.choice([1.5,3,6]),is_Firth_beta=r.choice([T,F]),pCutoffforFirth=0.1)
        if j%3:opt.update(condition=r.choice([c1,c2]))
        reg('Yr%02d'%j,r.choice(['q','b','bv','qv','bs','qs']),r.choice(['bed','vcf','pgen','sav']),bool(j%2),**opt)
    return a
def randomized(count=960):
    r=random.Random(567101479)
    cases=[]
    items={'impute_method':['best_guess','mean','minor'],'minMAC':[0.5,2,5,9,21],'minMAF':[0,0.004,0.06],'maxMissing':[0,0.025,0.2,1],'SPAcutoff':[1.3,2,3,6],'max_MAC_for_ER':[0,1,4,8,10],'markers_per_chunk':[1000,1017,1400],'is_Firth_beta':[T],'pCutoffforFirth':[0.03,0.1,0.5],'is_output_moreDetails':[T],'is_fastTest':[T],'is_noadjCov':[T],'is_imputed_data':[T],'minInfo':[0,0.1,0.7],'dosage_zerod_cutoff':[0.05,0.24,0.49],'dosage_zerod_MAC_cutoff':[5,17,55]}
    for j in range(count):
        fmt=r.choice(fmts)
        m=r.choice(['q','qv','ql','qs','q','b','bv','bl','bs','b'])
        kw={k:r.choice(items[k]) for k in r.sample(list(items),r.randrange(3,11))}
        if fmt in ['vcf','sav']:kw.update(vcfField=r.choice(['GT','DS']))
        if fmt in ['bed','bgen']:kw.update(AlleleOrder=r.choice(['ref-first','alt-first']))
        p='scan'
        if j%23==0:
            m=m[0]+'p';fmt='bed';p='public'
        elif j%7==0 and fmt=='bed':p='mini'
        elif j%5==0 and fmt!='bgen':
            kw.update(condition=r.choice([c1,c2,ids[6],ids[12],ids[19]]))
            if kw['condition']==c2 and r.random()<0.65:kw.update(weights_for_condition='0.75,1.25')
            if m.startswith('b') and j%3:kw.update(SPAcutoff=5,max_MAC_for_ER=0)
        elif j%11==0 and fmt!='pgen':kw.update(idstoIncludeFile='in/subset')
        cases.append(test('R%04d'%j,m,fmt,p,**kw))
    return cases
if __name__=='__main__':
    cs=initial()+sets()+randomized()
    print(len(cs))
    print(len(set(tuple(c[2][:-1]) for c in cs)))
    print([n for n,k,a in cs if any(x.startswith('--GMMATmodelFile') and not P(x.split('=')[1].replace('@/','ref/')).is_file() for x in a)][:50])
