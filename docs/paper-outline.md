# 논문 개요 (작성 가이드 W1·W2)

갱신: 2027-01-01. 등급: [증명] 식으로 닫힘 · [수치확인] 계산으로 확인 · [추측] 논증뿐.
2027-01-01 확인받음: 제안한 구성대로, 목표 학술지는 우선 PRB. 본문 초고는 `manuscript/main.tex` (v1). 그림 번호는 본문의 언급 순서에 맞춰 쌍 모형이 Fig. 4, 실공간 띠가 Fig. 5가 되었다.

## W1. 핵심 문장

> 쌍극자 카고메 스핀 얼음의 전하 질서 상태에서 지그재그 가장자리는 가장자리 자리당 2/3의 속박 전하를 갖는 극성 마감이고, 이 때문에 정확히 세 자리에 하나꼴의 전하 결함으로 재구성된다. 재구성과 그 자기장 계단은 장거리(로그)인 전하 부문이 정하고, 자화 0 고원의 폭은 단거리(지수 감쇠)인 dimer 쌍 에너지 w, 곧 벌크의 상수 하나가 정한다.

동사의 세기: 속박 전하, 결함 에너지의 식, 보상 밀도, 쌍 수의 상한은 "derive / prove". 재구성이 바닥상태라는 것과 계단은 "find". 고원 폭 2w는 "find numerically, consistent with".

제목 후보
- Polar edges of dipolar kagome spin ice: one-third charge reconstruction and a magnetization plateau set by a bulk pair energy
- Edge polarity and charge reconstruction in dipolar kagome spin ice

학술지: 미정. Regular Article 분량으로 쓴다(가이드: PRL을 노려도 완전한 원고를 먼저). 원고 틀은 REVTeX 4.2 `prb`로 두었고 정해지면 옵션만 바꾼다.

## 주장 목록

| # | 주장 | 등급 | 견고성 | 원고에서의 자리 |
|---|---|---|---|---|
| C1 | 총 자화 = −Σ Q_v r_v. 같은 전하 배치의 상태는 자화가 같다 | [증명] | 항등식, 스핀 상태에서 10⁻¹³로 재확인 | Sec. II 식 |
| C2 | 끝점 꼭짓점의 Q = 0 ⇔ dimer 하나. 깨끗한 지그재그 시료의 전하 질서 다양체 = dimer 덮기 | [증명] | N = 2 전수 열거 | Sec. II |
| C3 | 안락의자 변은 비극성. 일반 방향 변의 속박 전하는 세포당 (2k − h)/3 mod 1, 지그재그는 2/3 | [증명] | 대칭 논증(거울 × 시간반전) | Sec. III 식 + 부록 A |
| C4 | 결함 하나의 에너지 e₁(n)의 닫힌 식. 큰 폭에서 −ln(H/H₀), H₀ = 3.70. 안락의자는 폭과 무관한 양수 | [증명] + [수치확인] | 격자 합과 5자리 일치, 일곱 폭 | Sec. III 식, Fig. 2, 부록 B |
| C5 | 보상 밀도는 정확히 1/3. 띠에서 1/3이 최소 | [증명](값) + [수치확인](최소) | 전하 모형 H = 5.5~1000, 스핀 모형 정확 열거 줄 3~6개, ℓ 세 값 | Sec. IV, Fig. 3(a) |
| C6 | 가장자리 행 간격 4 이상에서 1/3 상태가 전체 스핀 공간의 최저 상태. 간격 2.5에서는 전하 질서가 없는 상태가 더 낮다 | [수치확인] | 주기 12칸, ℓ 세 값. 문턱의 식은 없음 | Sec. IV 문장 + 부록 |
| C7 | 변에 수직인 자기장이 결함 밀도의 계단을 만든다. ρ = 0이 되는 자기장 = −e₁/H | [수치확인] | 전하 모형, 유리수 181개 모두 안정 | Sec. V, Fig. 3(b), Table |
| C8 | 전하가 고정되면 에너지 차이는 dimer 쌍 상호작용뿐. n_meta + n_trans = 4, h₃ = 2h₀ + h₁ | [증명] | 항등식 | Sec. VI 식 |
| C9 | 높이 부문 에너지 = −w·N₂ + p·h_p. 벌크 타일링 일곱 개에서 잔차 2×10⁻⁴ D | [수치확인] | ℓ 세 값, 띠의 정확 열거에서 R² ≥ 0.975 | Sec. VI, Fig. 5, Table |
| C10 | w + p의 닫힌 식(ℓ = 0). 높이 부문의 상호작용은 e^(−√3π)로 감쇠 | [증명] + [수치확인] | 0.111341 대 0.111345 | Sec. VI 식 + 부록 C |
| C11 | N₂ ≤ 2 Σ min(f_i, f_j) | [증명] | 등호가 띠의 최저 상태에서 실현 | Sec. VI 식 |
| C12 | 자화 0 고원의 높이 항은 \|h\| < w. 두 문턱의 줄당 기울기가 모두 3w | [수치확인] | 줄 4~32개, ℓ 세 값, 7% 안. 담금질 상한 | Sec. VII, Fig. 6 |
| C13 | 육각형 시료에서도 결함 상태가 타일링보다 낮다(N ≥ 5). 최적 밀도는 1/3보다 낮고 크기와 함께 오른다 | [수치확인] | 담금질, 실행마다 값이 다름 | 부록(본문은 한 문장) |

견고하지 않은 것(C13, C6의 문턱 해석)은 본문 문장이 아니라 부록에 둔다.

## 넣지 않는 것

- 벌크 유한 온도 이론(KT–Potts 교차, 감수율과 강성). 전망 한 문단.
- 결함이 금지된 경우의 최저 타일링(중심 평면 + 포화 모서리)과 arctic 곡선 비유. 바닥상태가 아니므로 부록의 한 그림 이하.
- 변의 방향각 일반, 매달린 섬 마감, 차폐층. 식(C3)만 주고 계산은 후속.
- w 하나만의 닫힌 식, ℓ > 0의 닫힌 식.
- 뒤집을 수 있는 육각형 수 N_f에 의한 서술과 ε. 연구 중의 중간 변수였다. 원고에서는 w만 쓰고, 육각형 시료의 ε ≈ 3w는 각주 수준.

## W2. 그림 목록

| 그림 | 독자가 알게 되는 것 (캡션 첫 문장 후보) | 주장 | 상태 |
|---|---|---|---|
| Fig. 1 (두 단) | The zigzag edge of charge-ordered kagome ice carries a bound charge of 2/3 per edge site and is compensated by one charge defect per three sites; the armchair edge is neutral. | 배경, C3, C5 | **미작성. 구성 승인 필요** |
| Fig. 2 | The energy of an edge charge defect decreases logarithmically with the strip width at a zigzag edge and is width independent at an armchair edge. | C4 | 초안 `fig2_edge_energy` |
| Fig. 3 | The edge defect density locks to 1/3 at zero field and follows a staircase in a transverse field. | C5, C7 | 초안 `fig3_reconstruction_staircase` |
| Fig. 4 | (실공간) The reconstructed state of a strip: √3×√3 interior, one defect per three edge sites, and the domain walls introduced by removing or adding a defect. | C5, C12의 그림 설명 | **미작성. 승인 필요** |
| Fig. 5 | A two-parameter pair energy reproduces the dipolar energies of periodic dimer coverings. | C9 | 초안 `fig5_pair_model` |
| Fig. 6 | Both thresholds of the zero-magnetization plateau grow by 3w per zigzag chain, with w taken from the bulk. | C12 | 초안 `fig6_thresholds` |
| Fig. A1 | Hexagonal flakes: edge defects lower the energy below every dimer covering. | C13 | 기존 그림을 새 양식으로 |
| Fig. A2 | Narrow strips: where the reconstruction stops being the ground state. | C6 | 미작성 |

Fig. 1 제안: (a) 격자와 규약(섬, 꼭짓점 전하, dimer), (b) 지그재그와 안락의자 변의 전하 행 쌓임과 속박 전하, (c) 1/3 재구성된 변. 논문의 질문("열린 가장자리에서 전하 질서는 어떻게 끝나는가")이 보이게 한다.

색 규약(`figures/style.py`): 지그재그 주황, 안락의자 파랑. 섬 길이 ℓ = 0, 0.5, 0.8은 주황 원, 파랑 네모, 초록 세모. 채운 기호는 ρ < 1/3 쪽, 빈 기호는 ρ > 1/3 쪽.

## 절별 핵심 문장

| 절 | 핵심 문장 |
|---|---|
| I. Introduction | 전하 질서와 dimer 대응은 벌크에서 알려져 있으나, 열린 가장자리에서 전하 질서가 어떻게 끝나는지는 정전기 문제로 다뤄지지 않았다. |
| II. Model and exact relations | 아령 모형에서 상태는 꼭짓점 전하(단극자)와 그 위의 dimer 배치로 나뉘고, 자화는 전하만으로 정해진다(C1, C2). |
| III. Polar edges | 지그재그 마감은 2/3의 속박 전하를 가지며, 결함 하나를 넣는 에너지는 폭의 로그로 낮아진다(C3, C4). |
| IV. One-third reconstruction | 속박 전하를 지우는 결함 밀도는 정확히 1/3이고, 그 상태가 띠의 바닥상태다(C5, C6). |
| V. Field staircase | 변에 수직인 자기장은 결함 밀도와 짝지어져 계단을 만든다(C7). |
| VI. Height sector: a short-range pair energy | 전하가 고정된 뒤 남는 에너지는 meta dimer 쌍의 수로 셈해지고, 그 계수 w는 지수적으로 단거리인 벌크 상수다(C8~C11). |
| VII. Zero-magnetization plateau | 고원의 두 문턱은 ±w이고, 정전기 항은 폭과 함께 사라진다(C12). |
| VIII. Discussion | 손잡이(자기장, 섬 길이, 폭, 변의 방향)가 두 부문을 따로 조절한다. 측정 가능한 예측: 가장자리 결함 밀도 1/3, 고원 폭 2w. 유효 범위. |
| IX. Conclusion | 열린 가장자리의 전하 질서는 극성 마감의 정전기로 끝나고, 그 위의 자화 응답은 벌크의 쌍 에너지 하나로 정해진다. |
| App. A | 대칭 표와 속박 전하의 양자화 증명 |
| App. B | e₁(n)의 유도 |
| App. C | w + p의 유도 |
| App. D | 수치 세부: 열거, 담금질, 수렴, 육각형 시료(C13), 좁은 띠(C6) |

## 본문을 쓰기 전에 남은 일

1. 이 개요의 확인(핵심 문장, 그림 목록, 절 순서).
2. Fig. 1, Fig. 4의 구성 승인과 작성.
3. Table I(계단의 문턱, w와 p, 문턱 기울기)의 수치 대응표.
4. 참고문헌: 원문을 연 것만 확정. 극성 가장자리의 선행연구(h-BN 등)와 악마의 계단 문헌은 아직 원문을 열지 않았다.
5. 기호표: ρ, H, n, h, ℓ, D, w, p, N₂, h_p, e₁. 원고에서 ε와 N_f는 쓰지 않는다.

## 그림 번호 (2027-01-01 갱신)

Fig. 1 모멘트–전하–dimer 대응(신규, 두 단) · Fig. 2 극성 가장자리 개념도 · Fig. 3 결함 에너지 · Fig. 4 밀도와 계단 · Fig. 5 쌍 모형 · Fig. 6 실공간 띠 · Fig. 7 두 문턱.
