#!/usr/bin/env bash
# Deploy the server branch on the lab server.
#
#     bash /home/ubuntu/droma/droma/deploy/server/deploy.sh
#
# Pull, reinstall the package, restart both units, and say what is running.
# Every command below uses the conda environment by absolute path, so a shell
# without `conda activate` deploys the same thing.
set -euo pipefail

ROOT=/home/ubuntu/droma
ENV=/home/ubuntu/miniforge3/envs/droma
cd "$ROOT"

# The server branch only ever fast-forwards: it is a bookmark on a commit that
# is already on main, so this refuses to run anything main does not have.
git fetch origin server
git merge --ff-only origin/server
echo "deployed commit: $(git rev-parse --short HEAD) $(git log -1 --format=%s)"

# The API serves the installed package and the installed web assets, so a
# pull without this step leaves the running code behind. The script also
# deletes src/*.o first, which would otherwise be reused unoptimised.
PATH="$ENV/bin:$PATH" bash droma/scripts/install-r-package.sh

sudo systemctl restart droma-api droma-mcp
if systemctl cat droma-admin.service > /dev/null 2>&1; then
  sudo systemctl restart droma-admin
fi

for _ in $(seq 1 90); do
  curl -sf http://127.0.0.1:8000/api/health > /dev/null && break
  sleep 1
done
curl -s http://127.0.0.1:8000/api/health
echo
sudo systemctl is-active droma-api droma-mcp
