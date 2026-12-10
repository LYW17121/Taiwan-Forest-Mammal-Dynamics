library(readr)
library(dplyr)
library(tibble)

## 1. 讀入原始 DBSCAN 列表 ----
DBSCAN_LIST <- read_csv("R_2023-thesis/DBSCAN_LIST.csv")

## 2. 建立「DBSCANXY → 區域 / 區域內編號 / 全國編號」對照表 ----
# 這裡的 mapping 來自我們剛剛討論的結果：
# - 3 調整到 Central
# - North: 6, 10, 11
# - Central: 1, 2, 3, 4, 5, 12
# - South: 13, 14, 17
# - East: 7, 8, 9, 15, 16, 18, 19
# - 20, 21 之後會排除在主分析之外（下方另外標註為 "Offshore"）

cluster_map <- tibble(
  DBSCANXY = c(6, 10, 11,
               1, 2, 3, 4, 5, 12,
               13, 14, 17,
               7, 8, 9, 15, 16, 18, 19),
  Region = c(rep("North", 3),
             rep("Central", 6),
             rep("South", 3),
             rep("East", 7)),
  cluster_regional = c("N01","N02","N03",
                       "C01","C02","C03","C04","C05","C06",
                       "S01","S02","S03",
                       "E01","E02","E03","E04","E05","E06","E07"),
  cluster_RAI = sprintf("RAI%02d", 1:19)
)

## 3. 把 mapping 接到原始資料，並處理 0 / 20 / 21 ----
DBSCAN_LIST_new <- DBSCAN_LIST %>%
  left_join(cluster_map, by = "DBSCANXY") %>%
  mutate(
    # 給沒有對到 mapping 的幾個特例一個標籤，方便之後篩選
    Region = case_when(
      !is.na(Region) ~ Region,               # 已經有 mapping 的照用
      DBSCANXY %in% c(20, 21) ~ "Offshore",  # 外島
      DBSCANXY == 0 ~ "Unclustered",         # 未被 DBSCAN 分到群的點
      TRUE ~ NA_character_
    ),
    cluster_regional = ifelse(Region %in% c("Offshore","Unclustered"),
                              NA_character_, cluster_regional),
    cluster_RAI      = ifelse(Region %in% c("Offshore","Unclustered"),
                              NA_character_, cluster_RAI)
  )

## 4. 存成新的 CSV（建議不要直接覆蓋原始檔）----
write_csv(DBSCAN_LIST_new,
          "R_2023-thesis/DBSCAN_LIST_withRegion.csv")

library(dplyr)
library(readr)
library(tibble)

# 讀進剛剛加過 Region 的版本
DBSCAN_LIST_new <- read_csv("R_2023-thesis/DBSCAN_LIST_withRegion.csv")

## 1. 算每個 Region × DBSCANXY 的中心緯度（Y 座標平均） ----
cluster_centers <- DBSCAN_LIST_new %>%
  # 只保留本島四個主要區
  filter(Region %in% c("North", "Central", "South", "East")) %>%
  group_by(Region, DBSCANXY) %>%
  summarise(
    mean_Y = mean(Y, na.rm = TRUE),
    .groups = "drop"
  )

## 2. 在每個 Region 內，依由北到南排序，給 N01, C01... ----
cluster_map2 <- cluster_centers %>%
  group_by(Region) %>%
  arrange(desc(mean_Y), .by_group = TRUE) %>%  # Y 越大越北
  mutate(
    region_prefix    = substr(Region, 1, 1),          # N / C / S / E
    cluster_regional = paste0(region_prefix,
                              sprintf("%02d", row_number()))
  ) %>%
  ungroup() %>%
  # 3. 全島一起由北到南排，給 RAI01–RAI19
  arrange(desc(mean_Y)) %>%
  mutate(
    cluster_RAI = sprintf("RAI%02d", row_number())
  ) %>%
  select(DBSCANXY, Region, cluster_regional, cluster_RAI)

## 3. 把新的編號接回原始列表 ----
DBSCAN_LIST_final <- DBSCAN_LIST_new %>%
  # 先把舊的 cluster_regional / cluster_RAI 拿掉（如果原來就有）
  select(-matches("^cluster_regional$|^cluster_RAI$"), everything()) %>%
  left_join(cluster_map2, by = c("DBSCANXY", "Region"))

# 4. 存成最新版 CSV
write_csv(DBSCAN_LIST_final,
          "R_2023-thesis/DBSCAN_LIST_withRegion_NSorder.csv")
