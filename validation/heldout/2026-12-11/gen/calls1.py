#!/usr/bin/env python3
"""The step 1 calls of the held-out set: writes calls1.tsv (id, arguments of step1_fitNULLGLMM.R without
--outputPrefix and --nThreads; the runner adds them). Paths are relative to the set's directory."""
BASE = "--plinkFile=in/grm --phenoFile=in/pheno.txt --sampleIDColinphenoFile=IID --IsOverwriteVarianceRatioFile=TRUE"
TQ = "--phenoCol=yq --traitType=quantitative --covarColList=x1,x2,x3 --qCovarColList=x2"
TB = "--phenoCol=yb --traitType=binary --covarColList=x1,x2,x3 --qCovarColList=x2"
BASEQ = BASE.replace("in/grm ", "in/grm_seq ")
SP = lambda x: f"--sparseGRMFile=in/sp_{x}.mtx --sparseGRMSampleIDFile=in/sp_{x}.ids.txt"
FIT = "--useSparseGRMtoFitNULL=TRUE"
VR = "--useSparseGRMforVarRatio=TRUE"
calls = []
def c(i, a): calls.append((i, f"{BASE} {a}"))
c("qP", f"{TQ} --LOCO=TRUE")
c("bP", f"{TB} --LOCO=TRUE")
c("qS", f"{TQ} {FIT} {SP('a')}")
c("bS", f"{TB} {FIT} {SP('a')}")
c("qSs", f"{TQ} {FIT} {SP('a')} --skipVarianceRatioEstimation=TRUE")
c("bSs", f"{TB} {FIT} {SP('a')} --skipVarianceRatioEstimation=TRUE")
c("qSb", f"{TQ} {FIT} {SP('b')}")
def cq(i, a): calls.append((i, f"{BASEQ} {a}"))
cq("qSc", f"{TQ} {FIT} {SP('a')} --isCateVarianceRatio=TRUE")
cq("bSc", f"{TB} {FIT} {SP('a')} --isCateVarianceRatio=TRUE")
c("qSd", f"{TQ} {FIT} {SP('d')}")
c("qSm", f"{TQ} {FIT} {SP('a')} --numRandomMarkerforVarianceRatio=60")
c("qF", f"{TQ} {VR} {SP('a')} --LOCO=TRUE")
c("bF", f"{TB} {VR} {SP('a')} --LOCO=TRUE")
c("qFn", f"{TQ} {VR} {SP('a')} --LOCO=FALSE")
c("bFn", f"{TB} {VR} {SP('a')} --LOCO=FALSE")
cq("qFc", f"{TQ} {VR} {SP('a')} --LOCO=TRUE --isCateVarianceRatio=TRUE")
cq("bFc", f"{TB} {VR} {SP('a')} --LOCO=TRUE --isCateVarianceRatio=TRUE")
cq("qFc3", f"{TQ} {VR} {SP('a')} --LOCO=TRUE --isCateVarianceRatio=TRUE --cateVarRatioMinMACVecExclude=5,10.5,20.5 --cateVarRatioMaxMACVecInclude=10.5,20.5")
cq("qFcn", f"{TQ} {VR} {SP('a')} --LOCO=FALSE --isCateVarianceRatio=TRUE")
cq("qFq", f"{TQ} {VR} {SP('a')} --LOCO=TRUE")
c("qF0", f"--phenoCol=yq --traitType=quantitative {VR} {SP('a')} --LOCO=TRUE")
c("qFb", f"{TQ} {VR} {SP('b')} --LOCO=TRUE")
c("qFd", f"{TQ} {VR} {SP('d')} --LOCO=TRUE")
c("qFi", f"{TQ} {VR} {SP('a')} --LOCO=TRUE --invNormalize=TRUE")
c("qFr", f"{TQ} {VR} {SP('b')} --LOCO=TRUE --relatednessCutoff=0.1")
c("qFp", f"{TQ} {VR} {SP('c')} --LOCO=TRUE")
c("bFp", f"{TB} {VR} {SP('c')} --LOCO=TRUE")
c("qFsub", f"{TQ} {VR} {SP('sub')} --LOCO=TRUE")
c("qFo", f"{TQ} {VR} {SP('a')} --LOCO=TRUE --isCovariateOffset=FALSE")
c("qFm", f"{TQ} {VR} {SP('a')} --LOCO=TRUE --numRandomMarkerforVarianceRatio=60")
c("qFS", f"{TQ} {FIT} {VR} {SP('a')}")
c("bFS", f"{TB} {FIT} {VR} {SP('a')}")
c("qFsk", f"{TQ} {VR} {SP('a')} --LOCO=TRUE --skipVarianceRatioEstimation=TRUE")
TX = "--phenoCol=yx --traitType=quantitative --covarColList=x1,x2,x3 --qCovarColList=x2"
TBX = "--phenoCol=ybx --traitType=binary --covarColList=x1,x2,x3 --qCovarColList=x2"
c("qFx", f"{TX} {VR} {SP('a')} --LOCO=TRUE")
c("bFx", f"{TBX} {VR} {SP('a')} --LOCO=TRUE")
c("qSx", f"{TX} {FIT} {SP('a')}")
c("bSx", f"{TBX} {FIT} {SP('a')}")
c("qNoOpt", f"{TQ} {SP('a')} --LOCO=TRUE")
c("e_nomtx", f"{TQ} {VR} --sparseGRMFile=in/nonexistent.mtx --sparseGRMSampleIDFile=in/sp_a.ids.txt --LOCO=TRUE")
c("e_noids", f"{TQ} {VR} --sparseGRMFile=in/sp_a.mtx --sparseGRMSampleIDFile=in/nonexistent.txt --LOCO=TRUE")
c("e_noidsarg", f"{TQ} {VR} --sparseGRMFile=in/sp_a.mtx --LOCO=TRUE")
c("e_pcg", f"{TQ} {FIT} {SP('a')} --usePCGwithSparseGRM=TRUE")
with open("calls1.tsv", "w") as f:
    for i, a in calls: f.write(f"{i}\t{a}\n")
print(len(calls), "step 1 calls")
