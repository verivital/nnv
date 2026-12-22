cd ~/.matlab/R2024b_licenses

# The license is private, so this script does not contain its address. Set NNV_LICENSE_URL to a download link of a
# zip file with license.lic before running it, or put license.lic into ~/.matlab/R2024b_licenses yourself.
if [ -n "${NNV_LICENSE_URL:-}" ]; then
  curl --retry 100 --retry-connrefused -L -o license.zip "$NNV_LICENSE_URL"
  sleep 60
  ls -al
  unzip -o license.zip
  rm license.zip
else
  echo "NNV_LICENSE_URL is not set -> using the license.lic that is already in $PWD, if there is one"
fi

ls -al

cp -f license.lic /usr/local/matlab/licenses/

rm /usr/local/matlab/licenses/license_info.xml

cd /usr/local/matlab/extern/engines/python
python3 -m pip install .

# ADD STEPS TO INSTALL GUROBI

#cp -f gurobi.lic ~/gurobi1102/

#echo 'export GUROBI_HOME="~/gurobi1102/linux64"' >> ~/.bashrc
#echo 'export GRB_LICENSE_FILE="~/gurobi1102/gurobi.lic"' >> ~/.bashrc
#echo 'export PATH="${PATH}:${GUROBI_HOME}/bin"' >> ~/.bashrc
#echo 'export LD_LIBRARY_PATH="${LD_LIBRARY_PATH}:${GUROBI_HOME}/lib"' >> ~/.bashrc

# Ensure installation is correct
matlab -nodisplay -r "cd /home/ubuntu/toolkit/code/nnv/examples/Submission/VNN_COMP2025/; prepare_run; quit"

sudo apt install -y python3-pip 
pip install torch
pip install numpy 
pip install scipy

# For next year, let's fix gpu drivers to ensure no potential errors there...
# Enable GPU persistence mode (prevents driver unloading)
sudo nvidia-smi -pm 1

# Lock the kernenl verison and GPU drivers.
sudo apt-mark hold linux-image-generic linux-headers-generic nvidia-driver-535
sudo systemctl disable unattended-upgrades