# palfactor-lab — độ dài palindromic của tiền tố và yếu tố: census chính xác và từ cực trị chu kỳ sáu

Mô phỏng chính xác quy mô nhỏ bài toán của **A Sharp Bound on the
Palindromic Length of Factors and Binary Extremal Words**
([arXiv:2612.34732](https://arxiv.org/abs/2612.34732), nộp 21/12/2026).
Chỉ đọc abstract nên đây là **tái dựng tường minh**, không phải tái lập
bài báo. Abstract công bố: với `P(w)` là supremum độ dài palindromic
trên các tiền tố hữu hạn và `F(w)` trên các yếu tố (factor) hữu hạn của
từ `w`, Saarela (WORDS 2017) đã chứng minh `F(w) <= 2P(w)`; bài báo
cải thiện thành `F(w) <= 2P(w) - 1` khi `P(w)` hữu hạn, và xây dựng với
mọi `n >= 1` một từ nhị phân hữu hạn có `P(w) = n`, `F(w) = 2n - 1`;
từ `n >= 5` chỉ cần cấu trúc chu kỳ sáu; cận trên và tính chặt nhị phân
được hình thức hoá Lean 4 (khẳng định tác giả công bố, chưa tái lập).

## Mô hình tái dựng

- `PL(u)`: độ dài palindromic của `u` — số palindrome ít nhất ghép
  thành `u`. `P(w) = max PL` trên tiền tố, `S(w) = max PL` trên hậu tố
  (tức `P` của từ đảo ngược), `F(w) = max PL` trên mọi yếu tố.
- `PL` một từ bằng Manacher + DP trên hậu tố palindrome, đối chiếu
  oracle ngây thơ O(n³). `PL` mọi đoạn con bằng DP theo tiền tố
  palindrome của từng đoạn.
- **Bảng PL mọi từ** trên bảng chữ cái nhỏ (mã hoá cơ số 2/3 + bảng đảo
  ngược), dựng theo độ dài tăng dần từ phép tách tiền tố palindrome.
  Nhờ đó census đi trên cây trie: thêm một chữ cái chỉ tạo thêm các hậu
  tố làm yếu tố mới và một tiền tố mới, nên `P, F` cập nhật tăng dần —
  census **mọi từ nhị phân dài tới 20** (2.097.150 từ) và **mọi từ tam
  phân dài tới 12** đều chính xác từng từ.
- Quét mọi mẫu tuần hoàn nhị phân chu kỳ 1–8, từ ngẫu nhiên dài, leo
  đồi/ủ nhiệt săn từ cực trị, và một **xây dựng cực trị tường minh**
  tự tìm được bằng quét họ "đầu đảo ngược + đuôi chu kỳ sáu".

## Phát hiện chính (benchmark 8 bảng, ~54 giây)

- **Cận `F <= 2P - 1` đúng trên toàn census** (nhị phân dài ≤ 20, tam
  phân dài ≤ 12; `max(F - (2P-1)) = 0`), và cũng đúng với `S` thay `P`
  (áp cho từ đảo ngược). Nhưng ở quy mô nhỏ cận rất lỏng: `F - P <= 2`
  trên mọi từ nhị phân dài ≤ 20, `F = P` ở 84,0% từ dài 20, slack
  `2P-1-F` trung vị 3. Cực trị là hiện tượng hiếm và dài: tại độ dài
  20 chỉ 3.572/1.048.576 từ đạt `F = 2P-1`, tất cả với `P <= 3`.
- **Từ cực trị ngắn nhất**: nhị phân `P=2` cần dài 7 (`0010011`, 8 từ),
  `P=3` cần dài 14 (`01101011001011`, đúng 2 từ — cặp bù nhau), `P=4`
  không có từ nào dài ≤ 20. Tam phân rẻ hơn hẳn: `P=2/3/4` ở độ dài
  4/7/10 (`0102`, `0121021`, `0120210210`). Yếu tố cực trị trong các
  ví dụ này luôn là hậu tố, và `S = F = 2P-1`: cái khó dồn hết về phía
  hậu tố, tiền tố được giữ rẻ.
- **Chu kỳ sáu là ngưỡng thật**: mọi mẫu tuần hoàn nhị phân chu kỳ
  ≤ 5 đều có `P <= 3` trên tiền tố dài 160 (bị chặn), trong khi chu kỳ
  6 có đúng 6/27 mẫu nguyên thuỷ (bắt đầu bằng 0) với `P` tăng tuyến
  tính `P = F = 32` tại độ dài 96, `64` tại 192 — đúng các phép quay/bù
  của `011010`. Chu kỳ 7 có 14/63 mẫu, chu kỳ 8 có 48/120 mẫu không bị
  chặn. Điều này khớp định tính abstract "chu kỳ sáu đủ cho n >= 5":
  sáu là chu kỳ nhỏ nhất mà độ dài palindromic tiền tố thoát được.
- **Nhưng tiền tố thuần chu kỳ sáu không cực trị**: trên `(011010)^ω`,
  `F = P` (cả hai ~ độ dài/3), và mọi từ trong khoảng Hamming ≤ 1 của
  tiền tố chu kỳ sáu dài ≤ 72 cũng chỉ đạt `F <= P + 1`. Cực trị cần
  ghép cấu trúc: **đầu là một khúc đảo ngược của cùng từ chu kỳ sáu,
  đuôi là chính từ chu kỳ sáu** — đầu đảo ngược giữ mọi tiền tố rẻ
  trong khi đuôi, với tư cách yếu tố, mang `PL = 2P-1`. Họ tường minh
  này cho từ cực trị mọi `P = 5..24` đã kiểm chứng chính xác, độ dài
  ~`9P` (P chẵn: `reverse(u[:3(P-1)]) + u`, `u` tiền tố `(011010)^ω`
  dài `6(P-1)`; P lẻ: `reverse(u)[:3P-2] + u`, `u` tiền tố
  `(001101)^ω` dài `6P-8`). Đây là tái dựng của lab, không khẳng định
  trùng xây dựng của bài báo.
- **Leo đồi mù hụt dần**: ủ nhiệt tìm được cực trị `P=4, F=7` ở độ dài
  30 nhưng chỉ `F=8` cho `P=5` (cần 9) và `F=9` cho `P=6` (cần 11) —
  không có cấu trúc chu kỳ sáu thì tìm kiếm cục bộ không chạm cận.
- **Yếu tố trong thật sự khó hơn tiền tố/hậu tố là hiếm**: `F > max(P,S)`
  chỉ ở 3,45% từ nhị phân dài 20 (0% ở độ dài 7, 9 — chẵn lẻ độ dài
  cắn rõ ở quy mô nhỏ), và chưa từng vượt quá `max(P,S) + 1` trong
  census. `P` và `S` có cùng phân phối biên (đảo ngược là song ánh)
  nhưng lệch nhau từng từ.
- **Từ ngẫu nhiên**: `P, F` tăng tuyến tính (nhị phân dài 240:
  `P ≈ 38,4`, `F ≈ 38,5`; tam phân `P ≈ 74,2`, `F ≈ 74,5`) nhưng
  `F - P <= 2` trong mọi mẫu — cận `2P-1` chỉ chặt trên họ có cấu trúc,
  không phải hiện tượng điển hình. Trung bình census nhị phân dài 20:
  `P = 4,331`, `F = 4,494`.

Bắt/sửa trong lúc dựng: Manacher bản đầu khởi tạo `hi = 0` làm chỉ số
gương `d2` tràn ở từ dài 1, sửa `hi = -1` + test đối chiếu oracle giữ;
ủ nhiệt ở độ dài 14 không chạm cực trị `P=3` (chỉ 2 từ cực trị trong
16.384 từ) nên test dùng độ dài 16.

## Chạy

```bash
python3 -m unittest discover -s tests   # 21 test
python3 -m benchmarks.bench             # 8 bảng, ~54 giây
```

Thư viện chuẩn thuần, không phụ thuộc ngoài.

## English summary

Exact small-scale simulation of palindromic length over prefixes vs
factors (arXiv:2612.34732, abstract only — an explicit reconstruction,
not a reproduction). A PL table for all binary/ternary strings plus an
incremental trie walk gives a full census of binary words up to length
20 and ternary words up to length 12: `F <= 2P - 1` holds everywhere
but is loose (`F - P <= 2`, extremal words at length 20 all have
`P <= 3`); shortest binary extremal words have lengths 7 (P=2) and 14
(P=3), none for P=4 up to length 20, while ternary needs only 4/7/10.
Period six is the exact threshold for unbounded prefix palindromic
length among periodic binary words (all periods <= 5 have P <= 3;
exactly the rotations/complements of `011010` grow linearly), yet pure
period-six prefixes have `F = P`; extremal words need a reversed head
glued to a period-six tail, and an explicit such family is verified
for P = 5..24. Simulated annealing without that structure falls short
from P = 5 on.
