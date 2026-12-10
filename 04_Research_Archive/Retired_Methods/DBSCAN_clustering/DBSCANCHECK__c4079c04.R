## ==== Packages ====
library(readxl)   # read Excel
library(dplyr)    # data manipulation
library(dbscan)   # kNNdistplot + dbscan

## ==== 1. Read camera file (use Muntjac as example) ====

# base path of your Excel files
base_path <- "R_2023-thesis/herbOI2015-2024"

# Muntjac file path
muntjac_file <- file.path(base_path, "MuntjacOI2015-2024DBSCAN.xlsx")

# read data
MuntjacOI2015_2024 <- read_excel(muntjac_file)

# keep only rows with valid coordinates for DBSCAN
m_cc <- MuntjacOI2015_2024 %>%
  filter(!is.na(X), !is.na(Y))

message("Total rows: ", nrow(MuntjacOI2015_2024),
        "; with valid coords: ", nrow(m_cc))

# coordinates matrix (TWD97 / TM2, unit: meters)
coords <- m_cc %>%
  select(X, Y) %>%
  as.matrix()

## ==== 2. kNN distance plot to choose eps ====

# k is usually set equal to candidate minPts
k <- 4  # you can change to 3, 5, etc.

kNNdistplot(coords, k = k)
abline(h = 8000, col = "red")  # 8000 m = 8 km as a reference line

## ==== 3. Try multiple (eps_km, min_pts) combinations ====

param_grid <- expand.grid(
  eps_km  = c(5, 8, 10, 12),   # candidate eps in km
  min_pts = c(3, 4, 5)         # candidate minPts
)

# function to run dbscan for one parameter combination
run_one <- function(eps_km, min_pts, coords_mat) {
  eps_m <- eps_km * 1000  # convert km to m
  
  db <- dbscan::dbscan(coords_mat, eps = eps_m, minPts = min_pts)
  tab <- table(db$cluster)
  
  # cluster id 0 = noise
  n_noise   <- if ("0" %in% names(tab)) tab["0"] else 0
  n_cluster <- length(tab) - if ("0" %in% names(tab)) 1 else 0
  
  data.frame(
    eps_km    = eps_km,
    min_pts   = min_pts,
    n_cluster = n_cluster,
    n_noise   = as.integer(n_noise)
  )
}

# apply over all parameter combinations
res_list <- apply(param_grid, 1, function(p) {
  eps_km  <- as.numeric(p["eps_km"])
  min_pts <- as.numeric(p["min_pts"])
  run_one(eps_km = eps_km, min_pts = min_pts, coords_mat = coords)
})

res_summary <- do.call(rbind, res_list)

print(res_summary)
# =============================================================================
# 用 kNN 距離圖挑 DBSCAN 的 eps，並用參數網格快速比較不同 eps/minPts 的分群結果
#
# 這支腳本在做的事（白話到智力很低也能懂）：
# 你想用 DBSCAN 把相機點位（X, Y）按「空間距離」分成很多群。
# 但 DBSCAN 最難的是選參數：eps（鄰域半徑）和 minPts（成群最低點數）。
#
# 這支腳本分兩段：
# 1) 先用 kNN 距離圖（kNNdistplot）幫你「看」一個合理的 eps 範圍
# 2) 再用一個參數網格（eps_km × min_pts）把很多組參數都跑一遍，
#    快速比較每組參數會得到：幾個群（n_cluster）和多少噪音點（n_noise）。
#
# 最終你會得到一張 res_summary 表：
# 每一列是一組參數，告訴你這組參數分群結果大概長怎樣，
# 你就可以用它來決定「哪個 eps/minPts 比較合理」。
#
# -----------------------------------------------------------------------------
# 一、資料來源與假設
# -----------------------------------------------------------------------------
# 你讀入的是：
#   R_2023-thesis/herbOI2015-2024/MuntjacOI2015-2024.xlsx
#
# 你只拿其中的相機座標欄位：
# - X, Y（假設是 TWD97 / TM2，單位是「公尺」）
#
# DBSCAN 的距離計算會用這兩個欄位，所以：
# 1) X/Y 必須是數字
# 2) X/Y 的單位必須跟 eps 的單位一致（你這裡用公尺，所以 eps 也用公尺）
#
# -----------------------------------------------------------------------------
# 二、Step 1：讀檔 + 只保留有座標的相機
# -----------------------------------------------------------------------------
# m_cc <- MuntjacOI2015_2024 %>% filter(!is.na(X), !is.na(Y))
# 因為沒有座標就不能算距離，所以先丟掉。
#
# message(...) 會印出：
# - 總共有幾列（幾台相機）
# - 有幾台相機座標有效
#
# coords <- m_cc %>% select(X, Y) %>% as.matrix()
# coords 是一個「N×2 的座標矩陣」，DBSCAN 和 kNNdistplot 都吃這個格式。
#
# -----------------------------------------------------------------------------
# 三、Step 2：kNN 距離圖（用來估 eps 的「視覺提示」）
# -----------------------------------------------------------------------------
# kNNdistplot(coords, k = k)
#
# 這張圖在畫什麼（非常白話）：
# 對每一個相機點，找它「第 k 個最近的鄰居」距離是多少，
# 然後把所有點的這個距離由小到大排序畫出來。
#
# k 的選法常見做法是：
# - k ≈ minPts（或 minPts - 1）
# 你這裡用 k <- 4，通常表示你可能想試 minPts=4（或附近）。
#
# 怎麼看這張圖（最直覺）：
# - 前面一大段會很平（代表大多數點在這個距離內都找得到第 k 個鄰居）
# - 後面會突然變陡（代表開始出現「離群點 / 很孤立的點」）
# 那個「從平到陡」的轉折位置（膝點 / elbow）常被當作 eps 的候選值。
#
# abline(h = 8000, col = "red")
# 你畫一條水平線在 8000 m (= 8 km)，只是做參考：
# 「如果 eps 用 8 km，看看大概是在圖的哪個高度附近」。
#
# 重要提醒：
# 這條紅線不是答案，只是你用眼睛判斷的輔助線。
# 真正的 eps 仍要配合你的研究尺度與分群結果來選。
#
# -----------------------------------------------------------------------------
# 四、Step 3：用參數網格跑很多次 DBSCAN，快速比較結果
# -----------------------------------------------------------------------------
# param_grid <- expand.grid(
#   eps_km  = c(5, 8, 10, 12),
#   min_pts = c(3, 4, 5)
# )
#
# 意思是你要試：
# eps = 5/8/10/12 公里
# minPts = 3/4/5
# 總共 4×3=12 組參數。
#
# run_one() 會對每組參數做四件事：
# 1) 把 eps_km 轉成 eps_m（公尺）
# 2) 跑 dbscan(coords, eps=eps_m, minPts=min_pts)
# 3) 把分群結果用 table(db$cluster) 統計各群的點數
# 4) 算兩個你最關心的摘要：
#    - n_noise：cluster=0 的點有多少（噪音點）
#    - n_cluster：真正的群數（不含 0）
#
# res_list <- apply(param_grid, 1, function(p) {...})
# 這段就是把 12 組參數都跑一遍。
#
# res_summary <- do.call(rbind, res_list)
# 把 12 次的結果疊成一張表，最後 print 出來。
#
# -----------------------------------------------------------------------------
# 五、res_summary 怎麼解讀（避免未來自己誤判）
# -----------------------------------------------------------------------------
# res_summary 每一列代表：
# eps_km / min_pts 這組參數 → 會得到幾個群（n_cluster），以及多少噪音點（n_noise）。
#
# 直覺趨勢（通常會這樣，但不是絕對）：
# 1) eps 越大 → 越容易連成一群 → 群數可能變少、噪音點變少
# 2) minPts 越大 → 越難成群 → 群數可能變少、噪音點可能變多
#
# 你想避免的兩種極端：
# - 極端 A：n_cluster 很少（甚至 1 個超大群）→ eps 可能太大
# - 極端 B：n_noise 超多、n_cluster 很少 → eps 太小或 minPts 太大
#
# 你通常想找的是「合理折衷」：
# - 群數不會少到沒意義，也不會多到變碎片
# - 噪音點不會多到資料大部分都被丟到 0
# - 群的空間意義符合你想描述的「區域/樣區尺度」
#
# -----------------------------------------------------------------------------
# 六、這支腳本目前“沒有做”的事（避免你以為它做了）
# -----------------------------------------------------------------------------
# 1) 它只做參數比較，還沒有把 DBSCAN 群號寫回 Excel。
# 2) 它只用 Muntjac 的座標當範例讀檔；你真正要套到六物種，
#    還需要用你之前那支「CID→DBSCANXY lookup + join」的腳本。
# 3) 它只用 n_cluster / n_noise 做粗略評估；
#    沒有檢查每群的大小分布、空間形狀、是否跨越不合理地理障礙等。
# =============================================================================
