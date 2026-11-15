sub_file=/storage/gpfs_data/dampe/users/xiongzheng/SKIM/DEUTERON/SkimSkeleton/EventShow/EventShow.sub
echo ${sub_file}
condor_submit -spool -name sn01-htc.cr.cnaf.infn.it primary_unix_group=dampe ${sub_file}
sleep 0.5s