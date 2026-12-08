# setup virtualenv
echo 'setting up Python environement'
name='main_packages'
rm -rf $name
uv venv $name --python 3.9
source $name/bin/activate
uv pip install pip "setuptools<82" wheel
pip3 install tqdm biopython requests numpy
pip3 install git+https://github.com/davidbsauer/pyRONN
pip3 install git+https://github.com/davidbsauer/disembl
deactivate

name2='tmbed_packages'
rm -rf $name2
uv venv $name2
source $name2/bin/activate
uv pip install h5py numpy sentencepiece torch tqdm transformers typer biopython torchvision
### downloading and setting up tools
echo 'downloading tool software'
rm -rf tools
mkdir tools
cd ./tools/
git clone https://github.com/BernhoferM/TMbed
cd TMbed
uv pip install .
cd ../..
deactivate

## download BLAST
cd ./tools/
mkdir blast
cd ./blast
echo "this is written for the linux version of blast, you may need to modify for your architecture"
curl -s -L https://ftp.ncbi.nlm.nih.gov/blast/executables/blast+/LATEST/ncbi-blast-2.17.0+-x64-linux.tar.gz --output ncbi-blast-2.17.0+-x64-linux.tar.gz
tar -xvzf ncbi*.tar.gz
chmod +x ncbi-blast-2.17.0+/bin/makeblastdb
./ncbi-blast-2.17.0+/bin/makeblastdb -in ../../source_data/RCSB_PDB_sequences/pdb_seqres.txt -dbtype prot -out ../../source_data/RCSB_PDB_sequences/PDB_DB
cd ../..

## download dG script
curl -s -L https://raw.githubusercontent.com/ElofssonLab/dgpred/refs/heads/master/calc_dG.pl --output calc_dG.pl
