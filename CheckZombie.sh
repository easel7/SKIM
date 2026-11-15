#!/bin/sh
PARTICLE="Deuteron"
# ENERGY_RANGE="10TeV_100TeV"
# HADRON_LIST="FTFP"
# FIRST_FILE_NUMBER=0001
# LAST_FILE_NUMBER=0420

# ENERGY_RANGE="1TeV_10TeV"
# HADRON_LIST="FTFP"
# FIRST_FILE_NUMBER=0001
# LAST_FILE_NUMBER=2000

# ENERGY_RANGE="100GeV_1TeV"
# HADRON_LIST="FTFP"
# FIRST_FILE_NUMBER=0501
# LAST_FILE_NUMBER=2000

ENERGY_RANGE="10GeV_100GeV"
HADRON_LIST="FTFP"
FIRST_FILE_NUMBER=01001
LAST_FILE_NUMBER=10000

output_path=/storage/gpfs_data/dampe/users/xiongzheng/v6r0p15/flight
SUB_DIR=/storage/gpfs_data/dampe/users/xiongzheng/SKIM/DEUTERON/${ENERGY_RANGE}_${HADRON_LIST}/SUB
OUT_DIR=/storage/gpfs_data/dampe/users/xiongzheng/v6r0p15/skim/all${PARTICLE}-v6r0p15_${ENERGY_RANGE}_${HADRON_LIST}

for ID in $(seq -w ${FIRST_FILE_NUMBER} ${LAST_FILE_NUMBER}); 
do
    FILE=${OUT_DIR}/all${PARTICLE}-v6r0p15_${ENERGY_RANGE}_${HADRON_LIST}_part${ID}.root
    echo "Checking ${FILE} ..."
    SUB_FILE=${SUB_DIR}/skim_dampe_${PARTICLE}_${ENERGY_RANGE}_part${ID}.sub
    # 用 ROOT 检查 zombie、TTree entries 和直方图积分
    CHECK_RESULT=$(root -b -q -l -e "
        TFile *f = TFile::Open(\"${FILE}\");
        if(!f || f->IsZombie()) { 
            std::cout << \"ZOMBIE_DETECTED\" << std::endl; 
        } else {
            TTree *t = (TTree*)f->Get(\"newtree\");
            TH1D *h = (TH1D*)f->Get(\"h_energy_truth_cut_0\");
            if(!t) { std::cout << \"NO_TREE\" << std::endl; }
            else if(!h || h->Integral()<=0) { std::cout << \"EMPTY_HIST\" << std::endl; }
            else { std::cout << t->GetEntries() << std::endl; }
        }
        delete f;
    " | tail -n1)

    if [ "$CHECK_RESULT" == "ZOMBIE_DETECTED" ] || [ "$CHECK_RESULT" == "NO_TREE" ] || [ "$CHECK_RESULT" == "EMPTY_HIST" ] || [ "$CHECK_RESULT" -eq 0 ]; then
        echo "${FILE} is invalid (zombie, missing tree, empty histogram, or zero entries), resubmitting..."
        echo ${SUB_FILE}
        # condor_submit -spool -name sn01-htc.cr.cnaf.infn.it primary_unix_group=dampe ${SUB_FILE}
        JOB_NAME="skim${PARTICLE}_${ENERGY_RANGE}_p${ID}"
        # 对应的提交文件路径
        if condor_q | grep -q "$JOB_NAME"; then
            echo "${FILE} is already running in condor."
        else
            echo "${FILE} resubmitting ..."
            # 真正提交
            rm ${FILE}
            # condor_submit -spool -name sn01-htc.cr.cnaf.infn.it primary_unix_group=dampe ${SUB_FILE}
        fi
    else
        echo "${FILE} OK, entries = $CHECK_RESULT"
        rm /storage/gpfs_data/dampe/users/xiongzheng/SKIM/DEUTERON/${ENERGY_RANGE}_${HADRON_LIST}/ERR/errorFile_${PARTICLE}_${ENERGY_RANGE}_${HADRON_LIST}_part${ID}.err
        rm /storage/gpfs_data/dampe/users/xiongzheng/SKIM/DEUTERON/${ENERGY_RANGE}_${HADRON_LIST}/OUT/outputFile_${PARTICLE}_${ENERGY_RANGE}_${HADRON_LIST}_part${ID}.out
        rm /storage/gpfs_data/dampe/users/xiongzheng/SKIM/DEUTERON/${ENERGY_RANGE}_${HADRON_LIST}/LOG/logFile_${PARTICLE}_${ENERGY_RANGE}_${HADRON_LIST}_part${ID}.log
        rm /storage/gpfs_data/dampe/users/xiongzheng/SKIM/DEUTERON/${ENERGY_RANGE}_${HADRON_LIST}/LOG/all${PARTICLE}-v6r0p15_${ENERGY_RANGE}_${HADRON_LIST}_part${ID}.log
    fi
done

