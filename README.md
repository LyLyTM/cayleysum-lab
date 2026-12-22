# cayleysum-lab — đồ thị tổng Cayley ngẫu nhiên: ngưỡng K_k/C_ell giống G_{n,p}, K_{s,t} thì không

Mô phỏng chính xác quy mô nhỏ bài toán của **On subgraph thresholds in
random Cayley sum graphs** (Felix Joos, John Larkin, Letícia Mattos,
[arXiv:2612.35498](https://arxiv.org/abs/2612.35498), nộp
21/12/2026). Chỉ đọc abstract nên đây là **tái dựng tường minh**,
không phải tái lập bài báo. Abstract công bố: n nguyên tố, S ⊆ Z_n,
đồ thị tổng Cayley Γ_S nối hai đỉnh phân biệt x, y khi x+y ∈ S; khi
S chọn p-ngẫu nhiên (Γ_p), ngưỡng chứa K_k (3 ≤ k = o(log n)) và
C_ell (5 ≤ ell ≤ n/15) trùng ngưỡng của đồ thị nhị thức G_{n,p},
nhưng ngưỡng K_{s,t} thì khác. Với chu trình, kết quả đến từ khẳng
định xác định: n đủ lớn thì **mọi** S 4 phần tử đều chứa C_ell với
mọi ell trong khoảng đó (khẳng định tác giả công bố, chưa tái lập
chứng minh).

## Mô hình tái dựng

- Γ_S trên Z_n (n nguyên tố lẻ), vòng lặp x+x ∈ S bị bỏ. Γ_p: mỗi
  phần tử của Z_n vào S độc lập với xác suất p (Fraction, mọi xác
  suất đều chính xác).
- Census toàn bộ S (2^n, n ≤ 13) theo |S|=m cho K3/K4/K5/C5/K22/
  K23/K33; census toàn bộ đồ thị G_{n,p} theo số cạnh (n ≤ 7) làm
  oracle đối chứng — bản nhanh dùng bit-parallelism trên số nguyên
  lớn (mỗi đồ thị một bit), đối chiếu khớp bản vét cạn ở n=5.
- Kỳ vọng số bản sao chính xác: một tập đỉnh A là clique khi mọi
  tổng cặp của A nằm trong S, xác suất p^|tổng cặp|; tương tự
  K_{s,t} với p^|A+B| và C_ell với p^|tổng cạnh| — va chạm tổng làm
  kỳ vọng phình so với G_{n,p}.
- Kiểm khẳng định S 4 phần tử bằng đại diện affine {0,1,a,b} (phép
  x ↦ ux+v gửi S thành uS+2v và giữ nguyên đồ thị tới đẳng cấu),
  n tới 101. Thư viện chuẩn thuần, kề lưu bitmask nguyên.

## Phát hiện chính (benchmark 8 bảng, ~31 giây)

- **Bộ xương xác định**: số cạnh đúng m(n−1)/2 và bậc mọi đỉnh thuộc
  {m−1, m} khi |S|=m; số tam giác đúng **C(m,3)** bất kể S là gì
  (tam giác ↔ tập con 3 phần tử của S qua x=(s1+s2−s3)/2). G_{n,p}
  cùng mật độ có số cạnh dao động độ lệch chuẩn ~21 quanh 505 ở
  n=101, p=0,1 — Γ_p không dao động chút nào khi đã biết |S|.
- **Ngưỡng |S| sắc như dao**: |S| ≤ 2 thì Γ_S **không có chu trình
  nào** (mọi n=13/17/19, mọi S); |S| = 3 thì **mọi** S đều chứa K3,
  C5, C6, C7 (n=13/17 còn chứa mọi C_ell, 5 ≤ ell ≤ n). Hệ quả:
  P(K3 trong Γ_p) = P(C5 trong Γ_p) = P(Bin(n,p) ≥ 3) **chính xác**,
  n·p_{1/2} = 2,50 → 2,61 khi n=5 → 13, tiến về hằng số Poisson
  ≈2,67; G_{n,p} ở n=7 có n·p_{1/2}=2,07 (K3) và 2,62 (C5) — cùng
  cấp 1/n, hằng số khác, đúng tinh thần "ngưỡng trùng nhau".
- **C4 là ngoại lệ có cấu trúc**: |S|=3 chứa C4 (tương đương K22)
  khi và chỉ khi S là cấp số cộng 3 số hạng — 78/286 ở n=13,
  136/680 ở n=17, đúng n(n−1)/2 tập. |S|=4 vẫn còn S tránh C4
  (663/715 ở n=13) trong khi mọi C_ell, ell≥5, đã bị ép toàn bộ.
- **Ép buộc theo m**: K4 xuất hiện từ m=5 (195/1287 ở n=13) và bị
  ép từ m=7; K5 từ m=7 (78/1716), ép từ m=9; K23 từ m=4 (78/715),
  ép từ m=6; K33 từ m=5 (78/1287), ép từ m=7. Số S tối thiểu chứa
  H luôn là |tổng| tối thiểu của một bản sao cấu trúc (cấp số cộng).
- **Kỳ vọng phình, xác suất không phình — cơ chế K_{s,t}**: tỉ lệ
  E_Γ/E_G tại p=1/n là 1,00 (K3, đúng tuyệt đối), 4,27 (K4), 180
  (K5), 13,0 (C5), 61,5 (C6), 3,18 (K22), 15,4 (K23), 860 (K33),
  769 (K25). Nhưng xác suất chứa K22/K23 ở p=c/n lại **thấp hơn**
  G_{n,p} (n=7, c=3: K22 0,523 so 0,799; K23 0,259 so 0,382) và
  p_{1/2} của Γ_p cao hơn (K23: n·p_{1/2}=3,88 so 3,26 ở n=7, tăng
  3,43 → 4,71 khi n=5 → 13). Bản sao dồn cục: tịnh tiến A+t, B−t
  giữ nguyên A+B nên số sự kiện phân biệt chỉ ~n^{s+t−1} thay vì
  n^{s+t} bản sao — moment thứ nhất nói dối, đúng chỗ ngưỡng
  K_{s,t} tách khỏi G_{n,p}. Với K_k không có tịnh tiến thừa như
  vậy nên ngưỡng giữ nguyên.
- **Khẳng định 4 phần tử đúng sớm và rộng**: mọi đại diện affine
  của S 4 phần tử chứa C5…C10 ở mọi n=13…101 đã thử (4851/4851
  lớp ở n=101) — thậm chí |S|=3 đã ép C5…C10 ở n=13/17; ngoại lệ
  đầu tiên của |S|=3 là C8 (855/969) và C19 (513/969) ở n=19.
- **S cấu trúc giàu bản sao hơn hẳn S ngẫu nhiên cùng cỡ** (n=101):
  S là khoảng m=10 có K4=80, K22=11660, K23=20070 so trung bình
  ngẫu nhiên 0,9 / 1497 / 201; m=20: 2160 / 110670 / 461565 so
  146 / 31792 / 32066 — trong khi số tam giác hai bên bằng nhau
  tuyệt đối (120 và 1140). Cấu trúc cộng tính chỉ "thưởng" cho
  bản sao có va chạm tổng.

## Chạy

```bash
python3 -m unittest discover -s tests   # 23 test
python3 -u -m benchmarks.bench           # 8 bảng, ~31 giây
```

## English summary

Exact small-scale simulation of random Cayley sum graphs
(arXiv:2612.35498, abstract only — an explicit reconstruction).
Census over all S (n ≤ 13) and all binomial graphs (n ≤ 7, via
bit-parallel big-int census) with exact Fraction probabilities.
Findings: edge count m(n−1)/2, degrees in {m−1,m} and triangle
count exactly C(m,3) are deterministic given |S|=m; |S| ≤ 2 is
acyclic while every |S|=3 forces K3 and C5–C7, so
P(K3) = P(C5) = P(Bin(n,p) ≥ 3) exactly; C4 at |S|=3 iff S is a
3-term arithmetic progression; expected copy counts inflate over
G_{n,p} by sumset collisions (×860 for K33 at p=1/n) yet K_{s,t}
containment probability is *lower* than in G_{n,p} — copies cluster
because (A+t, B−t) share the same sumset, leaving only ~n^{s+t−1}
distinct events, which is exactly where the K_{s,t} threshold
separates. Every 4-set S contains C5…C10 for all primes tested up
to n=101 (affine representatives).

MIT License. Tác giả: Ly Ly.
