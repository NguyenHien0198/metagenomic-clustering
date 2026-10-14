# mgclust — Cấu trúc cụm của hệ vi sinh đường ruột trên không gian biểu diễn học sâu

Mã nguồn của nghiên cứu.

**Đăng ký trước (OSF):** https://osf.io/vr5bp (bản đăng ký, ngày 14/10/2026, đang embargo); project đi kèm: https://osf.io/ysqke. Kế hoạch phân tích đã đăng ký: `docs/analysis_plan.md` tại tag `prereg-v1.2.1`.

## Cấu trúc thư mục

```
R/          Tải dữ liệu (curatedMetagenomicData), PERMANOVA, sau này: DMM, MMUPHin, ANCOM-BC2, SparseDOSSA2
src/mgclust Thư viện Python: nạp dữ liệu, tiền xử lý (Pipeline), mô hình
scripts/    Các bước phân tích chạy từ dòng lệnh
data/       Dữ liệu sinh ra bởi R/01 (không đưa lên git; tạo lại bằng script)
results/    Bảng, hình, sessionInfo
docs/       Kế hoạch phân tích (đăng ký OSF), ghi chú
logs/       Log các lần chạy
```

## Cài đặt (Windows)

```bash
winget install RProject.R            # R 4.6.1 / Bioconductor 3.23
winget install astral-sh.uv
Rscript R/00_install_packages.R      # curatedMetagenomicData, MMUPHin, ANCOMBC, DirichletMultinomial, vegan
uv sync --python 3.12                # numpy, scikit-learn, PyTorch (CPU), skorch, umap-learn, scikit-bio
```

## Chạy lại Nội dung 1

```bash
Rscript R/01_build_dataset.R         # lọc mẫu, tải độ phong phú, bảng luồng chọn mẫu
uv run python scripts/02_describe.py # thống kê mô tả theo cohort, ảnh hưởng ngưỡng prevalence
Rscript R/02_permanova.R             # R² của cohort và bệnh (Aitchison)
```

## Tiêu chí chọn mẫu (R/01_build_dataset.R)

1. Nghiên cứu có nhãn CRC hoặc IBD trong curatedMetagenomicData 3.20 (MetaPhlAn 3).
2. Chỉ giữ ca bệnh và đối chứng khoẻ mạnh (loại adenoma, T2D, …).
3. Mẫu phân; người lớn (≥ 18 tuổi); không dùng kháng sinh tại thời điểm lấy mẫu.
4. Một mẫu cho mỗi cá thể (lần lấy mẫu sớm nhất).
5. Cohort đủ điều kiện **chẩn đoán** nếu có ≥ 20 ca bệnh và ≥ 20 đối chứng; đủ điều kiện **gom cụm trong nhóm bệnh** nếu có ≥ 20 ca bệnh.

## Kết quả Nội dung 1 (06/10/2026)

| Bộ dữ liệu | Cohort | Mẫu | Bệnh / đối chứng | Quốc gia |
|---|---|---|---|---|
| CRC | 10 (đều đủ điều kiện chẩn đoán) | 1.314 | 660 / 654 | JPN, CHN, DEU, FRA, AUT, USA, CAN, IND, ITA |
| IBD | 5 (chỉ NielsenHB_2014 đủ điều kiện chẩn đoán) | 912 | 640 / 272 | NLD, DNK, ESP, CHN, USA |

- **Mẫu trùng:** 78/80 mẫu của ThomasAM_2019_c trùng với YachidaS_2019 (r > 0,999, cùng người được giải trình tự lại) → loại cả cohort ThomasAM_2019_c. Nếu không loại, AUC LOCO của cohort này là 1,000 (rò rỉ dữ liệu). Thêm 1 cặp trùng trong GuptaA_2019 và 1 cặp trong NielsenHB_2014. Danh sách: `results/tables/*_near_duplicates.csv`.
- PERMANOVA (Aitchison, biên): CRC — cohort R² = 0,087, bệnh R² = 0,005; IBD bệnh nhân — cohort R² = 0,054.
- Với ngưỡng prevalence 10%: CRC giữ khoảng 220 loài (khoảng 98% độ phong phú).
- GuptaA_2019 và HanniganGD_2017 có độ sâu giải trình tự thấp (6–9 triệu reads) và độ phong phú loài thấp (~45 loài/mẫu).

## Kết quả Nội dung 2 — phân lớp đối chứng (cấu hình A, đặc trưng CLR, CRC)

`uv run python scripts/03_baseline_classification.py` (khoảng 12 phút, CPU)

| Giao thức | LASSO | Rừng ngẫu nhiên |
|---|---|---|
| Trong cohort (5-fold × 10), AUC trung vị qua 10 cohort | 0,730 | 0,763 |
| LOCO, chuẩn hoá toàn cục, AUC trung vị | 0,740 | 0,766 |
| LOCO, chuẩn hoá theo từng cohort, AUC trung vị | 0,771 | 0,802 |

Không có khác biệt có ý nghĩa giữa LASSO và RF, hay giữa hai cách chuẩn hoá (Wilcoxon qua 10 cohort, p = 0,32–0,85). HanniganGD_2017 gần như không phân biệt được (AUC ≈ 0,5). Dự đoán từng mẫu được lưu ở `results/predictions/` để so sánh cặp với các cấu hình B–D sau này.

Gom cụm đối chứng (PAM–JSD, DMM, k-means) **chưa chạy trên dữ liệu thật** — chỉ chạy sau khi đăng ký kế hoạch phân tích (`docs/analysis_plan.md`) trên OSF.

## Ghi chú kỹ thuật

- `returnSamples()` loại khoảng 8–9 loài hiếm không khớp với cây phân loại khi gộp cohort, và thêm hậu tố cho các tên loài rút gọn bị trùng (xem `logs/01_build_dataset.log`).
- SparseDOSSA2 đã bị gỡ khỏi Bioconductor 3.23; cài từ GitHub (`biobakery/SparseDOSSA2`) khi bắt đầu Nội dung 3, có thể cần Rtools.
