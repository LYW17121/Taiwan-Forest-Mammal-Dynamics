library(readr)
library(dplyr)

## 1. 讀入資料 ----
db <- read_csv("R_2023-thesis/DBSCAN_LIST_withRegion_NSorder.csv",
               show_col_types = FALSE)

# 主分析只看本島四區
main_regions <- c("North", "Central", "South", "East")

## 2. 統一欄位名稱：cluster_regional / CTA ----
# 有些檔案可能叫 cluster_regional.x / .y，或 cluster_CTA.x / cluster_RAI.x 等
# 這裡統一整理成：
#   - cluster_regional
#   - CTA  （全國編號，內容像 CTA01, CTA02）

if ("cluster_regional.y" %in% names(db)) {
  db <- db %>% rename(cluster_regional = cluster_regional.y)
} else if ("cluster_regional.x" %in% names(db)) {
  db <- db %>% rename(cluster_regional = cluster_regional.x)
}

if ("cluster_CTA.y" %in% names(db)) {
  db <- db %>% rename(CTA = cluster_CTA.y)
} else if ("cluster_CTA.x" %in% names(db)) {
  db <- db %>% rename(CTA = cluster_CTA.x)
} else if ("cluster_RAI.y" %in% names(db)) {
  db <- db %>% rename(CTA = cluster_RAI.y)
} else if ("cluster_RAI.x" %in% names(db)) {
  db <- db %>% rename(CTA = cluster_RAI.x)
}

## 3. Region 尺度的海拔跨度 ----
alt_span_region <- db %>%
  filter(Region %in% main_regions,
         !is.na(ALT)) %>%
  group_by(Region) %>%
  summarise(
    n_cam     = n(),
    ALT_min   = min(ALT, na.rm = TRUE),
    ALT_q25   = quantile(ALT, 0.25, na.rm = TRUE),
    ALT_med   = median(ALT, na.rm = TRUE),
    ALT_q75   = quantile(ALT, 0.75, na.rm = TRUE),
    ALT_max   = max(ALT, na.rm = TRUE),
    ALT_range = ALT_max - ALT_min,
    .groups   = "drop"
  )

## 4. cluster_regional 尺度的海拔跨度 ----
alt_span_cluster <- db %>%
  filter(Region %in% main_regions,
         !is.na(cluster_regional),
         !is.na(ALT)) %>%
  group_by(Region, cluster_regional) %>%
  summarise(
    n_cam     = n(),
    ALT_min   = min(ALT, na.rm = TRUE),
    ALT_q25   = quantile(ALT, 0.25, na.rm = TRUE),
    ALT_med   = median(ALT, na.rm = TRUE),
    ALT_q75   = quantile(ALT, 0.75, na.rm = TRUE),
    ALT_max   = max(ALT, na.rm = TRUE),
    ALT_range = ALT_max - ALT_min,
    .groups   = "drop"
  ) %>%
  arrange(Region, cluster_regional)

## 5. CTA 尺度的海拔跨度 ----
alt_span_CTA <- db %>%
  filter(Region %in% main_regions,
         !is.na(CTA),
         !is.na(ALT)) %>%
  group_by(CTA) %>%
  summarise(
    n_cam     = n(),
    ALT_min   = min(ALT, na.rm = TRUE),
    ALT_q25   = quantile(ALT, 0.25, na.rm = TRUE),
    ALT_med   = median(ALT, na.rm = TRUE),
    ALT_q75   = quantile(ALT, 0.75, na.rm = TRUE),
    ALT_max   = max(ALT, na.rm = TRUE),
    ALT_range = ALT_max - ALT_min,
    .groups   = "drop"
  ) %>%
  arrange(CTA)

## 6. 看結果 ----
alt_span_region
alt_span_cluster
alt_span_CTA

## 7. （可選）輸出成 CSV ----
write_csv(alt_span_region,
          "R_2023-thesis/ALT_span_by_Region.csv")

write_csv(alt_span_cluster,
          "R_2023-thesis/ALT_span_by_cluster_regional.csv")

write_csv(alt_span_CTA,
          "R_2023-thesis/ALT_span_by_CTA.csv")

library(readr)
library(dplyr)

## 1. 讀入資料 ----
db <- read_csv("R_2023-thesis/DBSCAN_LIST_withRegion_NSorder.csv",
               show_col_types = FALSE)

# 主分析只看本島四區
main_regions <- c("North", "Central", "South", "East")

## 2. 統一欄位名稱：cluster_regional / CTA ----
# 有些檔案可能叫 cluster_regional.x / .y，或 cluster_CTA.x / cluster_RAI.x 等
# 這裡統一整理成：
#   - cluster_regional
#   - CTA  （全國編號，內容像 CTA01, CTA02）

if ("cluster_regional.y" %in% names(db)) {
  db <- db %>% rename(cluster_regional = cluster_regional.y)
} else if ("cluster_regional.x" %in% names(db)) {
  db <- db %>% rename(cluster_regional = cluster_regional.x)
}

if ("cluster_CTA.y" %in% names(db)) {
  db <- db %>% rename(CTA = cluster_CTA.y)
} else if ("cluster_CTA.x" %in% names(db)) {
  db <- db %>% rename(CTA = cluster_CTA.x)
} else if ("cluster_RAI.y" %in% names(db)) {
  db <- db %>% rename(CTA = cluster_RAI.y)
} else if ("cluster_RAI.x" %in% names(db)) {
  db <- db %>% rename(CTA = cluster_RAI.x)
}

## 3. Region 尺度的海拔跨度 ----
alt_span_region <- db %>%
  filter(Region %in% main_regions,
         !is.na(ALT)) %>%
  group_by(Region) %>%
  summarise(
    n_cam     = n(),
    ALT_min   = min(ALT, na.rm = TRUE),
    ALT_q25   = quantile(ALT, 0.25, na.rm = TRUE),
    ALT_med   = median(ALT, na.rm = TRUE),
    ALT_q75   = quantile(ALT, 0.75, na.rm = TRUE),
    ALT_max   = max(ALT, na.rm = TRUE),
    ALT_range = ALT_max - ALT_min,
    .groups   = "drop"
  )

## 4. cluster_regional 尺度的海拔跨度 ----
alt_span_cluster <- db %>%
  filter(Region %in% main_regions,
         !is.na(cluster_regional),
         !is.na(ALT)) %>%
  group_by(Region, cluster_regional) %>%
  summarise(
    n_cam     = n(),
    ALT_min   = min(ALT, na.rm = TRUE),
    ALT_q25   = quantile(ALT, 0.25, na.rm = TRUE),
    ALT_med   = median(ALT, na.rm = TRUE),
    ALT_q75   = quantile(ALT, 0.75, na.rm = TRUE),
    ALT_max   = max(ALT, na.rm = TRUE),
    ALT_range = ALT_max - ALT_min,
    .groups   = "drop"
  ) %>%
  arrange(Region, cluster_regional)

## 5. CTA 尺度的海拔跨度 ----
alt_span_CTA <- db %>%
  filter(Region %in% main_regions,
         !is.na(CTA),
         !is.na(ALT)) %>%
  group_by(CTA) %>%
  summarise(
    n_cam     = n(),
    ALT_min   = min(ALT, na.rm = TRUE),
    ALT_q25   = quantile(ALT, 0.25, na.rm = TRUE),
    ALT_med   = median(ALT, na.rm = TRUE),
    ALT_q75   = quantile(ALT, 0.75, na.rm = TRUE),
    ALT_max   = max(ALT, na.rm = TRUE),
    ALT_range = ALT_max - ALT_min,
    .groups   = "drop"
  ) %>%
  arrange(CTA)

## 6. 看結果 ----
alt_span_region
alt_span_cluster
alt_span_CTA

## 7. （可選）輸出成 CSV ----
write_csv(alt_span_region,
          "R_2023-thesis/ALT_span_by_Region.csv")

write_csv(alt_span_cluster,
          "R_2023-thesis/ALT_span_by_cluster_regional.csv")

write_csv(alt_span_CTA,
          "R_2023-thesis/ALT_span_by_CTA.csv")

# =============================================================================
# DBSCAN 分區資料的「海拔跨度」摘要（Region / cluster_regional / CTA 三個尺度）
#
# 這支腳本在做的事：用 DBSCAN_LIST_withRegion_NSorder.csv 這張相機點位表，
# 分別在三個空間尺度上，計算相機海拔（ALT）的分布摘要與跨度（max-min）：
# 1) Region（North/Central/South/East）
# 2) cluster_regional（區域內的 DBSCAN 群集）
# 3) CTA（全國統一編號，例如 CTA01、CTA02…）
#
# 這份摘要用來回答很實務的問題：
# 「我用的空間分區（Region、cluster、CTA）各自涵蓋的海拔範圍有多大？」
# 如果某個分區本身海拔跨度很大，那後續把它當成同質單位（例如做平均、做趨勢）就要更小心，
# 因為它其實混了很多不同海拔的環境。
#
# -----------------------------------------------------------------------------
# 一、輸入資料
# -----------------------------------------------------------------------------
# 檔案：R_2023-thesis/DBSCAN_LIST_withRegion_NSorder.csv
# 每一列通常代表一台相機（或一個相機點位），重要欄位包括：
# - Region：大區（North/Central/South/East/可能還有離島或其他分類）
# - ALT：海拔（m）
# - cluster_regional（或 cluster_regional.x / cluster_regional.y）：區域內群集編號
# - CTA（可能叫 cluster_CTA.* 或 cluster_RAI.*）：全國統一群集編號（CTA01, CTA02…）
#
# -----------------------------------------------------------------------------
# 二、只分析本島四區
# -----------------------------------------------------------------------------
# main_regions = c("North", "Central", "South", "East")
# 也就是：
# - 若 Region 不在這四區（例如 offshore、island、NA 等），本腳本會排除不算。
#
# -----------------------------------------------------------------------------
# 三、先做「欄位名稱統一」（避免不同版本檔名不一樣）
# -----------------------------------------------------------------------------
# 你的 DBSCAN 表有時會出現以下常見狀況：
# - cluster_regional 可能叫 cluster_regional.x 或 cluster_regional.y
# - CTA 可能叫 cluster_CTA.x / cluster_CTA.y
# - 或者 CTA 被放在 cluster_RAI.x / cluster_RAI.y
#
# 這支腳本的做法是：
# 1) 優先用 *.y，沒有才用 *.x（因為通常 y 是 join 後保留的版本）
# 2) 最後把它們統一改名成：
#    - cluster_regional
#    - CTA
#
# 這樣後面計算就不用一直猜欄位名稱。
#
# -----------------------------------------------------------------------------
# 四、三種尺度分別算什麼（輸出的表格欄位）
# -----------------------------------------------------------------------------
# 無論在哪個尺度，輸出表格都會包含下面這些欄位（海拔統計摘要）：
# - n_cam     ：該分組有幾台相機（列數）
# - ALT_min   ：最小海拔
# - ALT_q25   ：第 25 百分位（Q1）
# - ALT_med   ：中位數（median）
# - ALT_q75   ：第 75 百分位（Q3）
# - ALT_max   ：最大海拔
# - ALT_range ：海拔跨度 = ALT_max - ALT_min
#
# 這組摘要最容易看懂的方式：
# - ALT_range 大：這個分組「海拔混得很雜」，不太像單一海拔帶
# - ALT_range 小：這個分組「海拔比較集中」
# - ALT_q25 / ALT_med / ALT_q75：可以看分布集中在哪個高度範圍，不只看極端值
#
# -----------------------------------------------------------------------------
# 五、三張輸出表各自代表什麼
# -----------------------------------------------------------------------------
# (1) alt_span_region：
#     以 Region 分組（North/Central/South/East）
#     用來快速掌握「四大區各自涵蓋的海拔範圍」。
#
# (2) alt_span_cluster：
#     以 Region + cluster_regional 分組
#     用來看「每個大區裡面，各 DBSCAN 群集涵蓋的海拔範圍」。
#     這張表最常用來檢查：某些 cluster 是否橫跨太多高度，可能需要再細分或另做分層。
#
# (3) alt_span_CTA：
#     以 CTA 分組（全國統一群集編號）
#     用來看「跨全國尺度的群集單位，海拔跨度到底多大」。
#     如果 CTA 單位本身 ALT_range 很大，代表 CTA 可能把不同高度的點混在一起，
#     後續若用 CTA 當作分析單位（例如做平均或趨勢）就要提高警覺。
#
# -----------------------------------------------------------------------------
# 六、輸出檔案（可選）
# -----------------------------------------------------------------------------
# 若你有開啟 write_csv，會輸出三張檔：
# - R_2023-thesis/ALT_span_by_Region.csv
# - R_2023-thesis/ALT_span_by_cluster_regional.csv
# - R_2023-thesis/ALT_span_by_CTA.csv
#
# 這些檔案的用途：方便你在論文撰寫、簡報或後續檢查時直接引用結果，
# 不用每次重跑才能看到海拔跨度。
# =============================================================================


