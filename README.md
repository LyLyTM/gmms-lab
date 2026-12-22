# gmms-lab — chia đồ vật công bằng theo maximin share nhóm/cặp, chính xác quy mô nhỏ

Mô phỏng chính xác quy mô nhỏ cơ chế của **Two Birds with One Market:
Improved Approximations of Groupwise and Pairwise Maximin Shares**
([arXiv:2612.33791](https://arxiv.org/abs/2612.33791), nộp 21/12/2026).
Chỉ đọc abstract nên đây là **tái dựng tường minh**, không phải tái lập
bài báo: đồ vật không chia nhỏ, giá trị cộng tính, chia đầy đủ. Với một
cách chia `A` và nhóm tác nhân `S`, tác nhân `i ∈ S` so `v_i(A_i)` với
maximin share của mình trong bài toán con `(S, ∪_{j∈S} A_j)`. GMMS lấy
tỉ lệ tệ nhất trên mọi nhóm con, PMMS chỉ trên từng cặp, MMS chỉ trên
toàn bộ. Abstract công bố luôn tồn tại cách chia đầy đủ đồng thời
`2/3`-GMMS và EF1 (trước đây `φ−1 ≈ 0,618`), và cách chia `4/5`-PMMS
(trước đây `(√17−1)/4 ≈ 0,781`), bằng ghép cặp tác nhân–đồ vật kèm giá
chặn giá trị cho mọi tác nhân rồi envy-cycle elimination biến thể (số
liệu tác giả công bố, chưa tái lập). Mọi số ở đây đều chính xác
(`Fraction`, MMS từng nhóm con bằng DP tập con, alpha tối ưu bằng vét
cạn mọi cách chia), thư viện chuẩn thuần.

## Mô hình

- `n` tác nhân, `m` đồ vật, giá trị nguyên không âm cộng tính.
- `alpha*(loại)`: alpha lớn nhất đạt được, vét cạn `n^m` cách chia;
  bản có ràng buộc EF1 tính cùng một lượt quét.
- Cơ chế đối chứng: maximum Nash welfare (MNW, tối đa tích tiện ích),
  round-robin chọn luân phiên, envy-cycle elimination (ECE: người
  không bị ai ghen nhận đồ tiếp theo, chu trình ghen xoay bó),
  matching+ece (tái dựng tinh thần abstract: giá proxy
  `p_g = max_j v_j(g)` chặn giá trị mọi tác nhân, ghép tác nhân–đồ vật
  tối đa tỉ lệ tệ nhất `v_i(g)/p_g`, phần còn lại ECE), và utilitarian
  (mỗi đồ vật cho người quý nhất).

## Phát hiện chính (benchmark 8 bảng, ~150 giây)

- **Quy mô nhỏ alpha\* không bao giờ xuống dưới 1**: census n=2..4,
  m=6..8 (185 instance) alpha\*_gmms min đúng 1,0000, trung vị
  1,0000–1,2143; leo đồi đối kháng 500 đột biến (n=3, m=7, giá trị
  0..4) cũng chỉ chạm đúng 1,0000, không phá được — hai mốc 2/3 và 4/5
  của abstract là hiện tượng tiệm cận/nhiều tác nhân, ở quy mô này
  cách chia 1-GMMS+EF1 luôn tồn tại trong mẫu. Ràng buộc EF1 **miễn
  phí tại tối ưu**: alpha\*_gmms+EF1 = alpha\*_gmms ở 40/40 instance
  kiểm riêng, và alpha\*_gmms = alpha\*_pmms 40/40 (nhóm toàn bộ hiếm
  khi là ràng buộc chặt vì alpha_mms cao hơn hẳn, min 8/7–20/17).
- **Khó nằm ở cơ chế, không nằm ở tồn tại**: matching+ece tái dựng phá
  mốc 4/5-PMMS 3/60 instance (n=3, m=8, min 7/10) dù alpha\* ≥ 1 —
  giá proxy `max_j v_j(g)` không thay được hệ giá thật của bài báo.
  Round-robin phá 4/5 ở 2/60 (min 13/17), ECE min 9/11 không phá mốc
  nào, MNW mạnh nhất: min 16/17 (n=3) và đúng 4/5 (n=4), EF1 90/90,
  khoảng cách tới alpha\* trung bình 0,076, chạm alpha\* 12/40, phúc
  lợi 97,3% utilitarian. Utilitarian alpha min 0, dưới 2/3 ở 24/60
  (n=3) và 21/30 (n=4), EF1 chỉ 30/60 và 6/30.
- **Giá của công bằng rất rẻ ở quy mô này**: phúc lợi tối đa dưới sàn
  gmms ≥ 2/3 + EF1 đạt trung bình 99,19% utilitarian (min 93,85%),
  pmms ≥ 4/5 đạt 98,95%, thậm chí gmms ≥ 1 + EF1 vẫn 98,07%
  (min 88,41%) — và sàn gmms ≥ 1 có/không EF1 cho cùng phúc lợi,
  khớp việc EF1 miễn phí tại tối ưu.
- **Thứ tự chọn là một biến công bằng thật**: round-robin trên 6 thứ
  tự (n=3, m=8) alpha_gmms trải trung bình 0,197, tối đa 0,605, thứ tự
  tệ nhất xuống 0,5000 — dưới cả mốc 2/3 dù thứ tự cố định không phá
  mốc. ECE nhạy thứ tự đồ vật: giảm dần theo giá trị max cho min 9/11
  trung bình 1,0056, tăng dần min 12/17, thứ tự gốc min 3/4.
- **Cấu trúc giá trị**: binary/identical/một đồ vật trội alpha\*_gmms
  min đúng 1,0000, MNW min 1,0000 ở cả bốn họ cấu trúc (kể cả
  zero-inflated alpha\* min 10/9), trong khi matching+ece tụt 4/5 ở
  identical và đồ vật trội, 6/7 ở zero-inflated.
- **Tăng m làm mọi thứ dễ hơn** (n=3, giá trị 1..10): m=6→10
  alpha\*_gmms min 1,0000→1,1250, trung vị 15/13→1,1914; min của
  matching+ece 3/5→17/18, ECE 3/4→11/12 — đồ vật càng nhiều so với
  tác nhân, tính không chia nhỏ càng ít cắn.

Bắt/sửa trong lúc dựng: phát hiện chu trình ghen theo một cạnh tùy ý
sót chu trình thật (mọi tác nhân đều bị ghen nhưng đường chọn không
khép vòng) làm ECE không có người nhận an toàn — sửa thành DFS trên
toàn đồ thị ghen + test hồi quy instance cụ thể; bản `best_alphas`
đầu tiên không ghi nhận alpha không bị chặn (mọi share bằng 0) — sửa
so sánh cặp tỉ lệ + test đối chiếu `best_alpha` từng loại.

## Chạy

```bash
python3 -m unittest discover -s tests   # 18 test, ~8 giây
python3 -m benchmarks.bench             # 8 bảng, ~150 giây
```

## English summary

Exact small-scale reconstruction of groupwise/pairwise maximin share
fair division (arXiv:2612.33791, abstract only): subset-DP maximin
shares, exhaustive best achievable alpha for MMS/PMMS/GMMS with and
without EF1, and five mechanisms (maximum Nash welfare, round-robin,
envy-cycle elimination, a price-proxy matching + ECE in the spirit of
the abstract, utilitarian). At this scale alpha* never drops below 1
— even under adversarial hill-climbing — and EF1 is free at the
optimum, so the paper's 2/3 and 4/5 constants are asymptotic
phenomena; the difficulty is algorithmic, as the price-proxy matching
breaks 4/5-PMMS on 3/60 instances while MNW stays strongest (min
16/17, mean gap 0.076 to alpha*). Fairness is cheap here (99.2% of
utilitarian welfare at the 2/3-GMMS+EF1 floor), picking order alone
can push round-robin to 0.5, and more goods per agent makes every
notion easier. Pure standard library, exact `Fraction` arithmetic.

## Giấy phép

MIT — xem `LICENSE`.
