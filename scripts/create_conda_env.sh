# Install Miniforge (conda-forge's distribution, ships mamba for fast solving)
cd ~/Scratch
wget https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh
bash Miniforge3-Linux-x86_64.sh -b -p ~/Scratch/miniforge3

source ~/Scratch/miniforge3/etc/profile.d/conda.sh

conda activate base
mamba env create -f ~/Scratch/2026_porpoisePollution/scripts/envs/wgbs_environment.yml -p ~/Scratch/conda_envs/wgbs
