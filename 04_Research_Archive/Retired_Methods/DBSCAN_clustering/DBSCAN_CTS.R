# ==== Load packages ====
install.packages(c("readxl", "dplyr", "dbscan","writexl","stringr", "purrr", "broom"))

library(readxl)   # for read_excel
library(dplyr)    # for data manipulation
library(dbscan)   # for DBSCAN clustering
library(writexl)  # for write_xlsx

# ==== Set base path ====
base_path <- "R_2023-thesis/herbOI2015-2024"

# ==== 1. Use one species file (e.g. Muntjac) to compute DBSCAN clusters ====

# Read Muntjac data
muntjac_file <- file.path(base_path, "MuntjacOI2015-2024.xlsx")
MuntjacOI2015_2024 <- read_excel(muntjac_file)

# Keep a copy of the raw table
m_raw <- MuntjacOI2015_2024

# ---- Remove rows with missing coordinates for DBSCAN ----
m_cc <- MuntjacOI2015_2024 %>%
  filter(!is.na(X), !is.na(Y))

# Optional: check how many cameras are excluded
message("Total cameras: ", nrow(MuntjacOI2015_2024),
        "; with valid coords: ", nrow(m_cc))

# Extract coordinates matrix
coords <- m_cc %>%
  select(X, Y) %>%
  as.matrix()

# ==== DBSCAN parameters ====
eps_km  <- 10       # e.g. 5 km neighborhood radius; adjust later if needed
eps_m   <- eps_km * 1000
min_pts <- 3       # minimum number of cameras to form a cluster

# Run DBSCAN on cameras with valid coordinates
db_res <- dbscan::dbscan(coords, eps = eps_m, minPts = min_pts)

# db_res$cluster: 0 = noise points, 1,2,3,... = cluster IDs
cluster_id <- db_res$cluster

# If you want to treat noise (0) as NA, you can do:
# cluster_id[cluster_id == 0] <- NA

# Add DBSCANXY to the subset table
m_cc$DBSCANXY <- cluster_id

# Create CID -> DBSCANXY lookup (only for cameras with coords)
cluster_lookup <- m_cc %>%
  select(CID, DBSCANXY) %>%
  distinct()

# ---- Merge DBSCAN back to the full Muntjac table ----
MuntjacOI2015_2024_DB <- m_raw %>%
  left_join(cluster_lookup, by = "CID")
# Cameras with missing X/Y will have DBSCANXY = NA

# Save Muntjac with DBSCAN column
muntjac_outfile <- file.path(base_path, "MuntjacOI2015-2024DBSCAN.xlsx")
writexl::write_xlsx(MuntjacOI2015_2024_DB, path = muntjac_outfile)
message("Saved: ", muntjac_outfile)

# ==== 2. Apply the same DBSCANXY (by CID) to all six species files ====

species_vec <- c("Sambar", "Muntjac", "WildBoar",
                 "Goat", "Macaque", "BlackBear")

for (sp in species_vec) {
  in_file  <- file.path(base_path, paste0(sp, "OI2015-2024.xlsx"))
  dat_sp   <- read_excel(in_file)
  
  dat_sp_db <- dat_sp %>%
    left_join(cluster_lookup, by = "CID")
  
  out_file <- file.path(base_path, paste0(sp, "OI2015-2024DBSCAN.xlsx"))
  writexl::write_xlsx(dat_sp_db, path = out_file)
  
  message("Finished: ", sp, " -> ", out_file)
}
table(cluster_lookup$DBSCANXY, useNA = "ifany")

# =============================================================================
# 用 Muntjac（山羌）相機座標跑 DBSCAN → 產生 DBSCANXY 分群 → 套用到六個物種檔案
#
# 這支腳本在做的事（超白話版）：
# 你想把全臺相機依「空間距離」分群（DBSCAN clustering），得到每台相機一個群號 DBSCANXY。
# 但你不想每個物種各跑一次（因為群的空間結構應該只跟相機座標有關，不跟物種有關）。
#
# 所以你用「其中一個物種檔案」當作相機座標來源（這裡用 MuntjacOI2015-2024.xlsx），
# 先用相機點位（X, Y）跑 DBSCAN，得到每個 CID 的 DBSCANXY，
# 再把這個 CID→DBSCANXY 的對照表（lookup）掛回六個物種檔案，
# 讓六個物種的資料都有同一套 DBSCANXY 欄位，方便後續分區統計與比較。
#
# 最終輸出是六個「加了 DBSCANXY 欄位」的新檔案：
# - SambarOI2015-2024DBSCAN.xlsx
# - MuntjacOI2015-2024DBSCAN.xlsx
# - WildBoarOI2015-2024DBSCAN.xlsx
# - GoatOI2015-2024DBSCAN.xlsx
# - MacaqueOI2015-2024DBSCAN.xlsx
# - BlackBearOI2015-2024DBSCAN.xlsx
#
# -----------------------------------------------------------------------------
# 一、套件與路徑
# -----------------------------------------------------------------------------
# install.packages(...)：第一次跑機器沒有這些套件才需要；已裝過就可註解掉。
# library(...)：讀 Excel、整理資料、跑 DBSCAN、寫 Excel。
#
# base_path：你的資料夾位置（所有物種 xlsx 都在這）
#
# -----------------------------------------------------------------------------
# 二、步驟 1：用 Muntjac 檔案建立 DBSCANXY 分群
# -----------------------------------------------------------------------------
# 1-1 讀入 MuntjacOI2015-2024.xlsx
# 這份檔案裡必須有至少這幾欄：
# - CID：相機代號（用來 join）
# - X, Y：座標（用來跑 DBSCAN）
#
# 1-2 保留原表 m_raw
# 原因：後面會用 left_join 把 DBSCANXY 掛回「完整表」，
# 包含那些座標缺失的相機（它們 DBSCANXY 會是 NA）。
#
# 1-3 過濾掉缺座標的相機（m_cc）
# 因為 DBSCAN 需要座標，X 或 Y 是 NA 的行沒辦法跑。
# message(...) 只是提醒你：總共多少相機？有座標的有多少？
#
# 1-4 取出座標矩陣 coords
# coords 只包含兩欄：X、Y，轉成 matrix 給 dbscan() 用。
#
# -----------------------------------------------------------------------------
# 三、DBSCAN 參數（你最需要記住的三件事）
# -----------------------------------------------------------------------------
# eps_km：鄰域半徑（多少距離內算「鄰居」）
# - 你寫 eps_km <- 10
# - eps_m  <- eps_km * 1000
# 代表：兩台相機距離在 10 公里內，就被視為鄰居候選。
#
# minPts：成群的最低點數
# - 你寫 min_pts <- 3
# 代表：至少要有 3 個點互相靠近（在 eps 的尺度內）才會形成一個 cluster。
#
# dbscan::dbscan(coords, eps=eps_m, minPts=min_pts)
# 回傳 db_res$cluster：
# - 0：噪音點（noise），代表它找不到足夠鄰居組成群
# - 1,2,3,...：群編號
#
# 你目前保留 0 不做處理（DBSCANXY=0 也算一種狀態）。
# 如果你想把 noise 視為「沒有群」而不是「第 0 群」，
# 可以把 0 改成 NA（你已經在註解中寫出做法）。
#
# 非常重要的直白提醒：
# eps 的單位一定要跟你的座標單位一致。
# 你用 eps_m（公尺）表示你假設 X/Y 是「公尺座標」（例如 TWD97 / TM2 3826）。
# 如果你的 X/Y 其實是經緯度（度），那 eps_m 這樣寫會整個錯掉。
# （你這裡看起來是 TM2，所以用公尺合理。）
#
# -----------------------------------------------------------------------------
# 四、把 DBSCAN 結果掛回 CID（建立 lookup）
# -----------------------------------------------------------------------------
# m_cc$DBSCANXY <- cluster_id
# 把 dbscan 的 cluster 結果放進有座標的那張表（m_cc）。
#
# cluster_lookup = m_cc %>% select(CID, DBSCANXY) %>% distinct()
# 這張表是整個腳本的核心：
# 「每個 CID 對應到一個 DBSCANXY」
# 後面要套用到其他物種，就是靠這張表去 join。
#
# -----------------------------------------------------------------------------
# 五、輸出 Muntjac 的 DBSCAN 版本
# -----------------------------------------------------------------------------
# MuntjacOI2015_2024_DB = m_raw %>% left_join(cluster_lookup, by="CID")
# - 有座標的 CID：會得到 DBSCANXY（可能是 0 或 1,2,3...）
# - 沒座標的 CID：DBSCANXY 會是 NA（因為 lookup 裡根本沒有它）
#
# writexl::write_xlsx(...) 存成：
# MuntjacOI2015-2024DBSCAN.xlsx
#
# -----------------------------------------------------------------------------
# 六、步驟 2：把同一套 DBSCANXY 套用到六個物種
# -----------------------------------------------------------------------------
# species_vec 定義六個物種檔案名的前綴。
#
# for 迴圈對每個物種做：
# 1) 讀入 spOI2015-2024.xlsx
# 2) 用 CID left_join(cluster_lookup)
# 3) 輸出成 spOI2015-2024DBSCAN.xlsx
#
# 這樣做的邏輯是：
# 「DBSCANXY 是相機空間分群，所以所有物種都應該共享同一套分群」
#
# 注意：這個前提成立的條件是：
# 六個物種檔案的 CID 集合應該相同（或至少大部分相同），
# 且 CID 的座標在不同物種檔案中是同一套相機位置。
#
# 如果某些物種檔案有額外 CID（Muntjac 檔案沒有出現過），
# 那些 CID 就會 join 不到 DBSCANXY → 會是 NA。
#
# -----------------------------------------------------------------------------
# 七、最後的檢查：cluster 分布
# -----------------------------------------------------------------------------
# table(cluster_lookup$DBSCANXY, useNA="ifany")
# 這會告訴你：
# - 每個 cluster 有多少台相機
# - noise(0) 有多少台相機
# - NA 有多少（理論上 lookup 裡不會有 NA，因為 lookup 只從有座標的 m_cc 來）
#
# 如果你看到 0 很多：
# 可能代表 eps 太小（點太分散不成群）或 minPts 太大。
#
# 如果你看到只有 1 群超大：
# 可能代表 eps 太大（太容易互相連在一起，全部變一坨）。
#
# -----------------------------------------------------------------------------
# 八、這份腳本最常被自己搞混的點（用最白話講）
# -----------------------------------------------------------------------------
# 1) DBSCANXY 是「相機的空間群號」，不是物種群號。
# 2) DBSCAN 的 eps 單位要跟 X/Y 一致；你這裡假設 X/Y 是公尺座標。
# 3) cluster=0 是噪音點；要不要把 0 當 NA，取決於你後續分析想怎麼定義「沒有群」。
# =============================================================================

