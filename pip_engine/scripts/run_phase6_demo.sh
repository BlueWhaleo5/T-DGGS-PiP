#!/usr/bin/env bash
# Demo Pha 6 bằng một lệnh (chạy trong WSL, sau scripts/sync_to_wsl.sh và `pip install --no-build-isolation -e .`):
#   1. bật Prometheus + Grafana (Docker Desktop trên Windows hoặc Docker Engine trong WSL),
#   2. sinh file điểm mẫu nếu chưa có,
#   3. chạy pipeline lặp liên tục, xuất metric ở :8000 -> Grafana http://localhost:3000 (dashboard «pip_engine» là trang chủ).
#   scripts/run_phase6_demo.sh [số giây chạy=600] [res=8]
# Dừng: Ctrl+C (pipeline), rồi `docker compose -f monitoring/docker-compose.yml down` (thêm -v để xóa dữ liệu).
# Ứng dụng bản đồ chạy riêng: streamlit run python/app.py  -> http://localhost:8501
set -euo pipefail
SECS="${1:-600}"
RES="${2:-8}"
HERE="$(cd "$(dirname "$0")/.." && pwd)"
[[ -f "$HOME/pip_venv/bin/activate" ]] && source "$HOME/pip_venv/bin/activate"
DOCKER=docker
command -v docker >/dev/null 2>&1 || DOCKER="/mnt/c/Program Files/Docker/Docker/resources/bin/docker.exe"
COMPOSE_FILE="$HERE/monitoring/docker-compose.yml"
# docker.exe (Docker Desktop trên Windows) không gắn được thư mục trong ổ Linux của WSL: dùng bản gốc trên ổ Windows (cùng quy ước
# PIP_SRC với scripts/sync_to_wsl.sh).
if [[ "$DOCKER" == *.exe ]]; then COMPOSE_FILE="$(wslpath -w "${PIP_SRC:-/mnt/d/Code/T-DGGS-PiP/pip_engine}/monitoring/docker-compose.yml")"; fi
"$DOCKER" compose -f "$COMPOSE_FILE" up -d
SAMPLE="$HOME/pip_phase6/sample_points.parquet"
[[ -f "$SAMPLE" ]] || python "$HERE/python/pipeline.py" make-sample --out "$SAMPLE" --n 2000000
echo "Grafana: http://localhost:3000   Prometheus: http://localhost:9090   metric: http://localhost:8000/metrics"
timeout "$SECS" python "$HERE/python/pipeline.py" run --points "$SAMPLE" --res "$RES" --batch 250000 --repeat 0 --sleep 0.25 \
  --metrics-port 8000 || true
