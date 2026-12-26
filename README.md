# transversal-lab — Cấu trúc transversal trong hệ đồ thị nhiễu ngẫu nhiên

Mô phỏng exact (số hữu tỉ `Fraction`, thư viện chuẩn thuần) cơ chế trong
*Transversal structures and universality in randomly perturbed graph
systems* (Li, Liu, Chang; arXiv:2612.40893, nộp 23/12/2026). Lab chỉ đọc
abstract của bài báo: **không** tái lập chứng minh ngưỡng tối ưu, số mũ
đếm cấu trúc hay tính phổ quát (universality) gốc. Mọi định nghĩa dưới
đây là hình thức hoá của lab; số liệu là của lab.

## Hình thức hoá

- Hệ đồ thị: `m` đồ thị màu trên cùng tập đỉnh `[n]`. Cấu trúc
  **transversal** là matching hoàn hảo (`m = n/2`) hoặc chu trình
  Hamilton (`m = n`) mà các cạnh gán song ánh được tới các màu, mỗi cạnh
  thuộc đồ thị của màu được gán.
- Nhiễu: mỗi cạnh thiếu trong một màu xuất hiện với xác suất `p` —
  độc lập theo màu (**independent**) hoặc qua một đồ thị ngẫu nhiên chung
  (**shared**).
- Hai họ cực trị identical-colour có bậc tối thiểu ~`n/2` nhưng **không**
  có cấu trúc transversal ở `p = 0`, nên ngưỡng nhiễu thấy exact ở `n`
  hữu hạn: **clique-split** (mọi màu là hai clique `A`, `B` với
  `|A| = n/2+1`, `|B| = n/2-1`; matching cần ≥1 cạnh chéo, Hamilton cần
  ≥2 cạnh chéo rời nhau) và **bip-split** (mọi màu là `K_{A,B}`; matching
  cần ≥1 cạnh trong `A`, Hamilton cần ≥2 cạnh trong `A`). Họ
  rotating-bipartite (bậc tối thiểu `n/2`, nền đã có transversal) làm đối
  chứng. Đếm cấu trúc theo số cạnh thiếu bằng DP tập con; xác suất tồn
  tại exact bằng công thức dạng đóng và đếm tập độc lập của đồ thị cặp
  thành công (Hamilton independent).

## Phát hiện chính (số liệu lab, benchmark 10 bảng ~55 giây)

1. **Independent rẻ hơn shared đúng ~số màu**: tỉ lệ `p½(shared)/p½(indep)`
   của clique-split là 3,93 → 5,95 → 7,96 → 9,97 cho matching
   (`n = 8,12,16,20`, số màu `n/2`) và 4,95 → 7,14 → 9,24 → 11,29 cho
   Hamilton (`n = 6,8,10,12`, số màu `n`) — tiến về đúng số màu từ dưới.
   Mỗi cạnh sửa chữa có `m` cơ hội độc lập trong mô hình independent,
   chỉ 1 cơ hội dùng chung trong shared.
2. **Ngưỡng họ parity là `n⁻²` (shared) và `n⁻³` (independent)**:
   `n²·p½(shared)` đứng yên 2,89 → 2,79 (matching) và 10,22 → 8,04
   (Hamilton); `n³·p½(indep)` đứng yên 5,88 → 5,60 và 12,40 → 8,55.
   Thấp hơn một thừa số `n` so với bậc tối ưu abstract công bố
   (`n⁻¹`/`n⁻²`): cản trở parity toàn cục có `Θ(n²)` cạnh sửa chữa nên
   **không** phải họ cực trị — họ tệ nhất phải có nút thắt chỉ `O(n)`
   cạnh sửa chữa. Bậc tối thiểu một mình không quyết định ngưỡng:
   rotating-bip `δ = n/2` đã có transversal ở `p = 0`, clique-split
   `δ = n/2-2` thì không.
3. **Kỳ vọng số cấu trúc giống hệt hai mô hình, phương sai thì không**:
   `E[#cấu trúc]` bằng nhau exact (một cấu trúc cần `k` cạnh thiếu, xác
   suất `p^k` cả hai mô hình), nhưng mô-men bậc hai shared lớn hơn hẳn.
   Tại `p = 0,01`, matching clique `n = 8`: `E = 10,80` cả hai, nhưng
   `P(tồn tại)` là 0,1399 (shared) so 0,4528 (indep); cận
   Paley–Zygmund 0,1315/0,3772 bám sát phía dưới. Kỳ vọng khổng lồ
   không có nghĩa chắc chắn tồn tại: Hamilton `p = 0,01` có
   `E = 2904` chu trình transversal kỳ vọng mà `P = 0,0056` (shared).
4. **Độ sắc ngưỡng do số cạnh sửa chữa quyết định**: `p90/p10` của
   matching (cần 1 cạnh sửa) là ~20–21, của Hamilton (cần 2 cạnh rời
   nhau) chỉ ~6–7 — đúng trực giác Poisson: một sự kiện hiếm đơn lẻ
   chuyển pha chậm hơn cặp sự kiện.
5. **Mẫu màu quy định khó hơn tồn tại, mẫu hằng khó nhất**: tại
   `p = 1/50`, clique indep `n = 8`: tồn tại Hamilton transversal
   `P = 0,5117`, mẫu hoán vị `01234567` được hiện thực `0,4405`, mẫu
   nửa-nửa `00001111` và xen kẽ `01010101` bằng nhau exact `0,0414`
   (chỉ cặp màu `{0,1}` được phép làm hai cạnh chéo), mẫu hằng
   `00000000` chỉ `0,0213` — khó hơn tồn tại 24 lần. Universality bị
   chi phối bởi mẫu ít màu nhất, không phải mẫu hoán vị.
6. **Chẵn lẻ số cạnh thiếu bị ép**: matching clique `n = 8` chỉ có số
   cạnh thiếu lẻ (`[0, 1080, 0, 1440, 0]`), Hamilton chỉ chẵn
   (`k = 2`: 29.030.400 cấu trúc); bip-split là ảnh gương. Khi
   `n ≡ 2 (mod 4)` hai phần đều chẵn nên clique-split có matching nền
   sẵn (n = 6: 18, n = 10: 5400) trong khi bip-split vẫn không — cản
   trở matching phụ thuộc `n mod 4`, cản trở Hamilton thì không.
7. **Bip-split ngưỡng cao hơn clique-split** dù cùng cỡ phần: cạnh sửa
   chữa ít hơn (`C(5,2) = 10` cạnh trong `A` so `5·3 = 15` cạnh chéo ở
   `n = 8`), `p½` matching shared 0,0670 so 0,0452, Hamilton shared
   0,1623 so 0,1398 — dù Hamilton bip chỉ cần 2 cạnh trong `A` bất kỳ
   (kể cả chung đỉnh) còn clique cần 2 cạnh chéo rời nhau.
8. **Số mũ đếm tại thang nhiễu của abstract**: `log E[#Hamilton]/(n log n)`
   của clique-split tại `p = 1/n` tăng 0,643 → 0,787 → 0,883
   (`n = 6,8,10`), tại `p = 1/n²` là 0,306 → 0,533 → 0,680 — số cấu
   trúc kỳ vọng đã siêu đa thức ngay ở thang mà xác suất tồn tại còn
   xa 1 trong mô hình shared.

## Chạy

```bash
PYTHONPATH=. python3 -m unittest discover -s tests   # 20 test
PYTHONPATH=. python3 benchmarks/bench.py             # 10 bảng, ~55 giây
```

## English summary

Exact rational-arithmetic lab for transversal perfect matchings and
Hamilton cycles in randomly perturbed graph systems (abstract of
arXiv:2612.40893 only; no reproduction of the optimal-threshold proof,
counting exponents, or universality results). Two identical-colour
parity families (clique-split and bipartite-split, minimum degree
~n/2, no transversal structure at p = 0) make the perturbation
threshold exactly computable at finite n, via subset DP counting by
missing edges, closed-form existence probabilities, and independent-set
counting for the independent Hamilton case. The independent model is
cheaper than the shared model by a factor approaching exactly the
number of colours; thresholds of these parity families scale as n^-2
(shared) and n^-3 (independent), one factor of n below the abstract's
optimal orders, so the worst case must come from a bottleneck family
with O(n) repair edges rather than a global parity obstruction.
Expected structure counts are identical in both models while variances
and existence probabilities differ sharply (E = 2904 expected Hamilton
cycles at P(exists) = 0.0056); prescribed colour patterns are hardest
when constant (24x harder than mere existence), with half-and-half and
alternating patterns exactly equal.
