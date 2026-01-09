Parallelized Boltz
==================

The pipeline is for accelarating Boltz prediction by parallalizing calculation in 4 GPUs respectively. 



Basic Operation
---------------
```shell
bash /mnt/public/wilsonmak/projects/boltz/boltz_run.sh -f INPUTFILE
```
INPUTFILE (.csv) must have columns “sequence” and “smiles”

Output
------

Summarized Result, named as “{INPUTFILE}_boltz_result.csv”, is outputted to a directory called “{INPUTFILE}_boltz_result”. In the directory, there is a subdirectory called “json_result”, containing all raw score predictions from boltz.

