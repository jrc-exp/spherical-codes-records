# Certified spherical-code records (295 non-redundant codes; 580 values of (D, N) lowered)

Every file in `records/` is read byte for byte and its maximal cosine is decided in exact integer arithmetic, rounded up to twelve decimals (`scripts/verify.py`). Each value is strictly below the effective table value min over N' >= N of cos(D, N') in the spherical-codes.org snapshot of 2026-12-18 (`baselines/plain.txt`). Regenerate this file with `python scripts/build_audit.py`.

- **Frontier = Yes (295):** not dominated by any larger code here. These are the codes to upload.
- **Frontier = No (285):** obtained by deleting points from the next larger frontier code; they lower the table's value for that N but are redundant for upload.
- **Row = No:** the table has no row for this N because a larger N already dominates it; the baseline and previous holder come from row N'.

| D | N | Frontier | Row | Baseline (N') | Ours (12-dec ceiling) | Exact gain | Contacts (1e-9) | Method | File | Previous holder (table reference, verbatim) |
|---:|---:|:---:|:---:|---:|---:|---:|---:|---|---|---|
| 3 | 348 | Yes | Yes | `0.980406219001` | `0.980399923025` | `+6.296e-06` | 690 | `r2subv5_D3_to_C3` | [code_3_348.csv](records/d3/code_3_348.csv) | Chance Kremer, 2026. |
| 3 | 363 | Yes | Yes | `0.981202544469` | `0.981201759068` | `+7.854e-07` | 723 | `r2subv5_D3_to_C3` | [code_3_363.csv](records/d3/code_3_363.csv) | Antoine Jay, 2026. |
| 3 | 416 | Yes | Yes | `0.983565852172` | `0.983549434797` | `+1.642e-05` | 831 | `r3_D3_0` | [code_3_416.csv](records/d3/code_3_416.csv) | Chance Kremer, 2026. |
| 3 | 435 | Yes | Yes | `0.984309394591` | `0.984307872354` | `+1.522e-06` | 864 | `r2subv5_D3_to_C3` | [code_3_435.csv](records/d3/code_3_435.csv) | Chance Kremer, 2026. |
| 3 | 461 | Yes | Yes | `0.985162709326` | `0.985162077316` | `+6.320e-07` | 920 | `r3_C5_0` | [code_3_461.csv](records/d3/code_3_461.csv) | Junsik Back, 2026. |
| 3 | 500 | Yes | Yes | `0.986336768654` | `0.986333578019` | `+3.191e-06` | 980 | `D5_0` | [code_3_500.csv](records/d3/code_3_500.csv) | Chance Kremer, 2026. |
| 3 | 501 | Yes | Yes | `0.986364389926` | `0.986355651351` | `+8.739e-06` | 1002 | `D3_1_deep` | [code_3_501.csv](records/d3/code_3_501.csv) | Junsik Back, 2026. |
| 3 | 504 | Yes | Yes | `0.986431166860` | `0.986428931784` | `+2.235e-06` | 1002 | `D3_0` | [code_3_504.csv](records/d3/code_3_504.csv) | Chance Kremer, 2026. |
| 3 | 521 | Yes | Yes | `0.986873541909` | `0.986872780788` | `+7.611e-07` | 1026 | `r2sub_D3_to_C3+final_polish` | [code_3_521.csv](records/d3/code_3_521.csv) | Chance Kremer, 2026. |
| 3 | 522 | Yes | Yes | `0.986891405445` | `0.986886477625` | `+4.928e-06` | 1047 | `subv5_D3_to_C3` | [code_3_522.csv](records/d3/code_3_522.csv) | Chance Kremer, 2026. |
| 3 | 530 | Yes | Yes | `0.987084719506` | `0.987080336206` | `+4.383e-06` | 1060 | `sub_D5_to_C5` | [code_3_530.csv](records/d3/code_3_530.csv) | Chance Kremer, 2026. |
| 3 | 534 | Yes | Yes | `0.987196285794` | `0.987185589163` | `+1.070e-05` | 1071 | `D3_0` | [code_3_534.csv](records/d3/code_3_534.csv) | Chance Kremer, 2026. |
| 3 | 549 | Yes | Yes | `0.987535473242` | `0.987530171576` | `+5.302e-06` | 1101 | `r2subv5_D3_to_C3` | [code_3_549.csv](records/d3/code_3_549.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 3 | 554 | Yes | Yes | `0.987643223722` | `0.987641838118` | `+1.386e-06` | 1104 | `D3_0_s2` | [code_3_554.csv](records/d3/code_3_554.csv) | Henry Cohn, 2026. |
| 3 | 556 | Yes | Yes | `0.987689251675` | `0.987689112187` | `+1.395e-07` | 1105 | `C5_0` | [code_3_556.csv](records/d3/code_3_556.csv) | Chance Kremer, 2026. |
| 3 | 560 | Yes | Yes | `0.987779122474` | `0.987774006533` | `+5.116e-06` | 1119 | `r3u_D3_0` | [code_3_560.csv](records/d3/code_3_560.csv) | Chance Kremer, 2026. |
| 3 | 561 | Yes | Yes | `0.987802152301` | `0.987797179292` | `+4.973e-06` | 1122 | `subv5_D3_to_C3` | [code_3_561.csv](records/d3/code_3_561.csv) | Chance Kremer, 2026. |
| 3 | 564 | Yes | Yes | `0.987864126642` | `0.987854248097` | `+9.879e-06` | 1122 | `r2subv5_D3_to_C3` | [code_3_564.csv](records/d3/code_3_564.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 3 | 566 | Yes | Yes | `0.987911103673` | `0.987906973429` | `+4.130e-06` | 1131 | `D3_0` | [code_3_566.csv](records/d3/code_3_566.csv) | Henry Cohn, 2026. |
| 3 | 567 | Yes | Yes | `0.987927916293` | `0.987921349180` | `+6.567e-06` | 1130 | `C5_0` | [code_3_567.csv](records/d3/code_3_567.csv) | Chance Kremer, 2026. |
| 3 | 569 | Yes | Yes | `0.987965290896` | `0.987964509332` | `+7.816e-07` | 1125 | `r2sub_D3_to_C3` | [code_3_569.csv](records/d3/code_3_569.csv) | Chance Kremer, 2026. |
| 3 | 570 | Yes | Yes | `0.987989040983` | `0.987988889451` | `+1.515e-07` | 1134 | `subv5_D3_to_C3` | [code_3_570.csv](records/d3/code_3_570.csv) | Chance Kremer, 2026. |
| 3 | 587 | Yes | Yes | `0.988321834331` | `0.988318678223` | `+3.156e-06` | 1158 | `subv5_D3_to_C3` | [code_3_587.csv](records/d3/code_3_587.csv) | Chance Kremer, 2026. |
| 3 | 599 | Yes | Yes | `0.988553858739` | `0.988549595033` | `+4.264e-06` | 1197 | `r2sub_D3_to_C3` | [code_3_599.csv](records/d3/code_3_599.csv) | Chance Kremer, 2026. |
| 3 | 603 | Yes | Yes | `0.988629776278` | `0.988628527921` | `+1.248e-06` | 1206 | `subv5_D3_to_C3` | [code_3_603.csv](records/d3/code_3_603.csv) | Chance Kremer, 2026. |
| 3 | 604 | Yes | Yes | `0.988647394805` | `0.988645835635` | `+1.559e-06` | 1192 | `r2subv5_D2_to_C2` | [code_3_604.csv](records/d3/code_3_604.csv) | Chance Kremer, 2026. |
| 3 | 609 | Yes | Yes | `0.988740174006` | `0.988739533787` | `+6.402e-07` | 1188 | `D3_1_s2` | [code_3_609.csv](records/d3/code_3_609.csv) | Chance Kremer, 2026. |
| 3 | 618 | Yes | Yes | `0.988898575670` | `0.988893527378` | `+5.048e-06` | 1236 | `D3_0_s2` | [code_3_618.csv](records/d3/code_3_618.csv) | Chance Kremer, 2026. |
| 3 | 620 | Yes | Yes | `0.988936389421` | `0.988932410117` | `+3.979e-06` | 1236 | `subv5_D3_to_C3` | [code_3_620.csv](records/d3/code_3_620.csv) | Chance Kremer, 2026. |
| 3 | 623 | Yes | Yes | `0.988994027133` | `0.988991336959` | `+2.690e-06` | 1236 | `subv5_D3_to_C3` | [code_3_623.csv](records/d3/code_3_623.csv) | Henry Cohn, 2026. |
| 3 | 624 | Yes | Yes | `0.989007565087` | `0.989003681983` | `+3.883e-06` | 1251 | `r2subv5_D3_to_C3` | [code_3_624.csv](records/d3/code_3_624.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 3 | 630 | Yes | Yes | `0.989098106632` | `0.989091192112` | `+6.915e-06` | 219 | `r2subv5_D3_to_C3` | [code_3_630.csv](records/d3/code_3_630.csv) | Chance Kremer, 2026. |
| 3 | 632 | Yes | Yes | `0.989137369824` | `0.989134853223` | `+2.517e-06` | 1248 | `subv5_D3_to_C3` | [code_3_632.csv](records/d3/code_3_632.csv) | Chance Kremer, 2026. |
| 3 | 633 | Yes | Yes | `0.989156426944` | `0.989151092017` | `+5.335e-06` | 1263 | `sub_D3_to_C3` | [code_3_633.csv](records/d3/code_3_633.csv) | Chance Kremer, 2026. |
| 3 | 636 | Yes | Yes | `0.989211551286` | `0.989211196829` | `+3.545e-07` | 1260 | `r2subv5_D3_to_C3` | [code_3_636.csv](records/d3/code_3_636.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 3 | 638 | Yes | Yes | `0.989247630790` | `0.989243234075` | `+4.397e-06` | 1266 | `subv5_S6_to_C3` | [code_3_638.csv](records/d3/code_3_638.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 3 | 639 | Yes | Yes | `0.989263939819` | `0.989261310748` | `+2.629e-06` | 1266 | `r2subv5_D3_to_C3` | [code_3_639.csv](records/d3/code_3_639.csv) | Chance Kremer, 2026. |
| 3 | 640 | Yes | Yes | `0.989277841706` | `0.989266223221` | `+1.162e-05` | 1278 | `T_0` | [code_3_640.csv](records/d3/code_3_640.csv) | Chance Kremer, 2026. |
| 3 | 644 | Yes | Yes | `0.989340392480` | `0.989335928213` | `+4.464e-06` | 1281 | `sub_D3_to_C3` | [code_3_644.csv](records/d3/code_3_644.csv) | Chance Kremer, 2026. |
| 3 | 650 | Yes | Yes | `0.989436020862` | `0.989432585198` | `+3.436e-06` | 1292 | `subv5_D3_to_C3+final_polish` | [code_3_650.csv](records/d3/code_3_650.csv) | Chance Kremer, 2026. |
| 3 | 654 | Yes | Yes | `0.989500180903` | `0.989497706376` | `+2.475e-06` | 1299 | `r2subv5_D3_to_C3` | [code_3_654.csv](records/d3/code_3_654.csv) | Chance Kremer, 2026. |
| 3 | 656 | Yes | Yes | `0.989536176457` | `0.989535322322` | `+8.541e-07` | 1296 | `r2subv5_D3_to_C3` | [code_3_656.csv](records/d3/code_3_656.csv) | Junsik Back, 2026. |
| 3 | 657 | Yes | Yes | `0.989555821219` | `0.989541588529` | `+1.423e-05` | 1308 | `subv5_D3_to_C3` | [code_3_657.csv](records/d3/code_3_657.csv) | Junsik Back, 2026. |
| 3 | 660 | Yes | Yes | `0.989592995269` | `0.989579954830` | `+1.304e-05` | 1317 | `r2subv5_D3_to_C3` | [code_3_660.csv](records/d3/code_3_660.csv) | Chance Kremer, 2026. |
| 3 | 668 | Yes | Yes | `0.989710691205` | `0.989697472449` | `+1.322e-05` | 1326 | `r2subv5_D3_to_C3` | [code_3_668.csv](records/d3/code_3_668.csv) | Junsik Back, 2026. |
| 3 | 672 | Yes | Yes | `0.989771495352` | `0.989769564087` | `+1.931e-06` | 1323 | `subv5_D3_to_C3` | [code_3_672.csv](records/d3/code_3_672.csv) | Chance Kremer, 2026. |
| 3 | 677 | Yes | Yes | `0.989850786385` | `0.989848513827` | `+2.273e-06` | 1350 | `D3_0` | [code_3_677.csv](records/d3/code_3_677.csv) | Chance Kremer, 2026. |
| 3 | 678 | Yes | Yes | `0.989868097805` | `0.989854481994` | `+1.362e-05` | 1344 | `D3_0` | [code_3_678.csv](records/d3/code_3_678.csv) | Chance Kremer, 2026. |
| 3 | 680 | Yes | Yes | `0.989902147246` | `0.989898406059` | `+3.741e-06` | 1350 | `D3_0` | [code_3_680.csv](records/d3/code_3_680.csv) | Chance Kremer, 2026. |
| 3 | 681 | Yes | Yes | `0.989913226175` | `0.989905079282` | `+8.147e-06` | 1359 | `subv5_D3_to_C3` | [code_3_681.csv](records/d3/code_3_681.csv) | Chance Kremer, 2026. |
| 3 | 684 | Yes | Yes | `0.989940178241` | `0.989939510245` | `+6.680e-07` | 1368 | `subv5_T_to_D2` | [code_3_684.csv](records/d3/code_3_684.csv) | Chance Kremer, 2026. |
| 3 | 690 | Yes | Yes | `0.990030430690` | `0.990029780682` | `+6.500e-07` | 1359 | `r2_D3_0` | [code_3_690.csv](records/d3/code_3_690.csv) | Chance Kremer, 2026. |
| 3 | 698 | Yes | Yes | `0.990148566594` | `0.990146382871` | `+2.184e-06` | 1395 | `subv5_S6_to_C3` | [code_3_698.csv](records/d3/code_3_698.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 3 | 710 | Yes | Yes | `0.990318905661` | `0.990311886483` | `+7.019e-06` | 1404 | `subv5_D3_to_C3` | [code_3_710.csv](records/d3/code_3_710.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 3 | 711 | Yes | Yes | `0.990330498022` | `0.990323731552` | `+6.766e-06` | 1415 | `r2_C5_0` | [code_3_711.csv](records/d3/code_3_711.csv) | Chance Kremer, 2026. |
| 3 | 712 | Yes | Yes | `0.990345957157` | `0.990332664181` | `+1.329e-05` | 1420 | `subv5_D5_to_C5` | [code_3_712.csv](records/d3/code_3_712.csv) | Junsik Back, 2026. |
| 3 | 713 | Yes | Yes | `0.990360309529` | `0.990358803213` | `+1.506e-06` | 1389 | `D3_0_s2` | [code_3_713.csv](records/d3/code_3_713.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 3 | 714 | Yes | Yes | `0.990372910399` | `0.990366304512` | `+6.606e-06` | 1419 | `r2subv5_D3_to_C3` | [code_3_714.csv](records/d3/code_3_714.csv) | Chance Kremer, 2026. |
| 3 | 715 | Yes | Yes | `0.990386671821` | `0.990380446706` | `+6.225e-06` | 1405 | `D5_1_deep` | [code_3_715.csv](records/d3/code_3_715.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 3 | 716 | Yes | Yes | `0.990404155372` | `0.990394004692` | `+1.015e-05` | 1416 | `D3_0_deep` | [code_3_716.csv](records/d3/code_3_716.csv) | Chance Kremer, 2026. |
| 3 | 717 | Yes | Yes | `0.990408398304` | `0.990403555085` | `+4.843e-06` | 1405 | `D5_0` | [code_3_717.csv](records/d3/code_3_717.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 3 | 725 | Yes | Yes | `0.990503191836` | `0.990501796947` | `+1.395e-06` | 1446 | `D3_1_s2` | [code_3_725.csv](records/d3/code_3_725.csv) | Chance Kremer, 2026. |
| 3 | 735 | Yes | Yes | `0.990636479860` | `0.990635389738` | `+1.090e-06` | 1461 | `r2subv5_D3_to_C3` | [code_3_735.csv](records/d3/code_3_735.csv) | Chance Kremer, 2026. |
| 3 | 737 | Yes | Yes | `0.990666931399` | `0.990661947396` | `+4.984e-06` | 1434 | `subv5_D3_to_C3` | [code_3_737.csv](records/d3/code_3_737.csv) | Chance Kremer, 2026. |
| 3 | 738 | Yes | Yes | `0.990676822245` | `0.990670846853` | `+5.975e-06` | 1461 | `r2subv5_D3_to_C3` | [code_3_738.csv](records/d3/code_3_738.csv) | Chance Kremer, 2026. |
| 3 | 741 | Yes | Yes | `0.990719096874` | `0.990710298288` | `+8.799e-06` | 1482 | `r2subv5_D3_to_C3` | [code_3_741.csv](records/d3/code_3_741.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 3 | 747 | Yes | Yes | `0.990790233923` | `0.990788695892` | `+1.538e-06` | 1491 | `r2subv5_D3_to_C3` | [code_3_747.csv](records/d3/code_3_747.csv) | Chance Kremer, 2026. |
| 3 | 749 | Yes | Yes | `0.990811939766` | `0.990810383959` | `+1.556e-06` | 1494 | `r2sub_D3_to_C3` | [code_3_749.csv](records/d3/code_3_749.csv) | Chance Kremer, 2026. |
| 3 | 750 | Yes | Yes | `0.990816568667` | `0.990814298663` | `+2.270e-06` | 1494 | `subv5_S6_to_C3` | [code_3_750.csv](records/d3/code_3_750.csv) | Chance Kremer, 2026. |
| 3 | 752 | Yes | Yes | `0.990847884736` | `0.990842380473` | `+5.504e-06` | 1482 | `S6_0` | [code_3_752.csv](records/d3/code_3_752.csv) | Chance Kremer, 2026. |
| 3 | 756 | Yes | Yes | `0.990889361537` | `0.990889358840` | `+2.697e-09` | 1500 | `T_0` | [code_3_756.csv](records/d3/code_3_756.csv) | Chance Kremer, 2026. |
| 3 | 770 | Yes | Yes | `0.991063370434` | `0.991058973707` | `+4.397e-06` | 1506 | `subv5_D3_to_C3` | [code_3_770.csv](records/d3/code_3_770.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 3 | 772 | Yes | Yes | `0.991076638956` | `0.991075261838` | `+1.377e-06` | 1540 | `subv5_T_to_D2` | [code_3_772.csv](records/d3/code_3_772.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 3 | 773 | Yes | Yes | `0.991091641812` | `0.991086755270` | `+4.887e-06` | 1524 | `r2subv5_D3_to_C3` | [code_3_773.csv](records/d3/code_3_773.csv) | Chance Kremer, 2026. |
| 3 | 774 | Yes | Yes | `0.991100657046` | `0.991095979489` | `+4.678e-06` | 1554 | `D3_0_s2` | [code_3_774.csv](records/d3/code_3_774.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 3 | 776 | Yes | Yes | `0.991130556089` | `0.991123840676` | `+6.715e-06` | 1542 | `r2subv5_D3_to_C3+final_polish` | [code_3_776.csv](records/d3/code_3_776.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 3 | 779 | Yes | Yes | `0.991159266620` | `0.991158693901` | `+5.727e-07` | 1539 | `r2subv5_D3_to_C3` | [code_3_779.csv](records/d3/code_3_779.csv) | Chance Kremer, 2026. |
| 3 | 780 | Yes | Yes | `0.991170587488` | `0.991169196185` | `+1.391e-06` | 1527 | `r2subv5_D3_to_C3` | [code_3_780.csv](records/d3/code_3_780.csv) | Chance Kremer, 2026. |
| 3 | 783 | Yes | Yes | `0.991206990330` | `0.991197046092` | `+9.944e-06` | 1560 | `subv5_D3_to_C3` | [code_3_783.csv](records/d3/code_3_783.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 3 | 785 | Yes | Yes | `0.991229307889` | `0.991222872179` | `+6.436e-06` | 1557 | `subv5_D3_to_C3` | [code_3_785.csv](records/d3/code_3_785.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 3 | 786 | Yes | Yes | `0.991235722257` | `0.991227701188` | `+8.021e-06` | 1551 | `r2subv5_D3_to_C3` | [code_3_786.csv](records/d3/code_3_786.csv) | Chance Kremer, 2026. |
| 3 | 798 | Yes | Yes | `0.991372292224` | `0.991370365055` | `+1.927e-06` | 1593 | `subv5_D3_to_C3` | [code_3_798.csv](records/d3/code_3_798.csv) | Chance Kremer, 2026. |
| 3 | 801 | Yes | Yes | `0.991400676003` | `0.991398696596` | `+1.979e-06` | 1602 | `r2subv5_D3_to_C3` | [code_3_801.csv](records/d3/code_3_801.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 3 | 806 | Yes | Yes | `0.991451678360` | `0.991443966802` | `+7.712e-06` | 1599 | `D3_0_s2` | [code_3_806.csv](records/d3/code_3_806.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 3 | 807 | Yes | Yes | `0.991464718632` | `0.991463299647` | `+1.419e-06` | 1605 | `r2subv5_D3_to_C3` | [code_3_807.csv](records/d3/code_3_807.csv) | Henry Cohn, 2026. |
| 3 | 809 | Yes | Yes | `0.991493686308` | `0.991485183921` | `+8.502e-06` | 1597 | `subv5_D3_to_C3+final_polish` | [code_3_809.csv](records/d3/code_3_809.csv) | Chance Kremer, 2026. |
| 3 | 810 | Yes | No | `0.991498684160` (811) | `0.991493941951` | `+4.742e-06` | 1614 | `subv5_S6_to_C3` | [code_3_810.csv](records/d3/code_3_810.csv) | Chance Kremer, 2026. |
| 3 | 818 | Yes | Yes | `0.991567312299` | `0.991559592378` | `+7.720e-06` | 1629 | `r2subv5_D3_to_C3` | [code_3_818.csv](records/d3/code_3_818.csv) | Chance Kremer, 2026. |
| 3 | 820 | Yes | Yes | `0.991587909732` | `0.991587742856` | `+1.669e-07` | 1638 | `T_0` | [code_3_820.csv](records/d3/code_3_820.csv) | Chance Kremer, 2026. |
| 3 | 822 | Yes | Yes | `0.991613976047` | `0.991608498527` | `+5.478e-06` | 1611 | `r2subv5_D3_to_C3` | [code_3_822.csv](records/d3/code_3_822.csv) | Chance Kremer, 2026. |
| 3 | 824 | Yes | Yes | `0.991633581266` | `0.991626429214` | `+7.152e-06` | 1635 | `subv5_D3_to_C3` | [code_3_824.csv](records/d3/code_3_824.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 3 | 830 | Yes | Yes | `0.991693499822` | `0.991693281829` | `+2.180e-07` | 1665 | `D5_0` | [code_3_830.csv](records/d3/code_3_830.csv) | Chance Kremer, 2026. |
| 3 | 831 | Yes | Yes | `0.991703532283` | `0.991701108061` | `+2.424e-06` | 1655 | `C5_1_s2` | [code_3_831.csv](records/d3/code_3_831.csv) | Chance Kremer, 2026. |
| 3 | 832 | Yes | Yes | `0.991714516019` | `0.991708720542` | `+5.795e-06` | 1665 | `D5_0` | [code_3_832.csv](records/d3/code_3_832.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 3 | 833 | Yes | Yes | `0.991726262034` | `0.991723466671` | `+2.795e-06` | 1647 | `r2subv5_D3_to_C3` | [code_3_833.csv](records/d3/code_3_833.csv) | Chance Kremer, 2026. |
| 3 | 834 | Yes | Yes | `0.991733580048` | `0.991727875928` | `+5.704e-06` | 1659 | `colab_D3_0` | [code_3_834.csv](records/d3/code_3_834.csv) | Chance Kremer, 2026. |
| 3 | 836 | Yes | Yes | `0.991754146837` | `0.991752073039` | `+2.074e-06` | 1670 | `r3u_C5_0` | [code_3_836.csv](records/d3/code_3_836.csv) | Chance Kremer, 2026. |
| 3 | 837 | Yes | Yes | `0.991763497181` | `0.991760013466` | `+3.484e-06` | 1660 | `C5_0` | [code_3_837.csv](records/d3/code_3_837.csv) | Chance Kremer, 2026. |
| 3 | 840 | Yes | Yes | `0.991795020711` | `0.991788985166` | `+6.036e-06` | 1656 | `sub_D3_to_C3` | [code_3_840.csv](records/d3/code_3_840.csv) | Chance Kremer, 2026. |
| 3 | 841 | Yes | Yes | `0.991810190631` | `0.991796938826` | `+1.325e-05` | 1665 | `C5_1` | [code_3_841.csv](records/d3/code_3_841.csv) | Chance Kremer, 2026. |
| 3 | 842 | Yes | Yes | `0.991819148120` | `0.991802290352` | `+1.686e-05` | 1678 | `subv5_D5_to_C5+final_polish` | [code_3_842.csv](records/d3/code_3_842.csv) | Chance Kremer, 2026. |
| 3 | 843 | Yes | Yes | `0.991827822862` | `0.991822468944` | `+5.354e-06` | 1680 | `subv5_D3_to_C3` | [code_3_843.csv](records/d3/code_3_843.csv) | Chance Kremer, 2026. |
| 3 | 845 | Yes | Yes | `0.991841200412` | `0.991839413659` | `+1.787e-06` | 1695 | `sub_D5_to_C5` | [code_3_845.csv](records/d3/code_3_845.csv) | Chance Kremer, 2026. |
| 3 | 847 | Yes | Yes | `0.991856053197` | `0.991852505370` | `+3.548e-06` | 1690 | `D5_0` | [code_3_847.csv](records/d3/code_3_847.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 3 | 854 | Yes | Yes | `0.991922359132` | `0.991920955622` | `+1.404e-06` | 1703 | `casc_from855_d36` | [code_3_854.csv](records/d3/code_3_854.csv) | Chance Kremer, 2026. |
| 3 | 855 | Yes | Yes | `0.991932340563` | `0.991921227846` | `+1.111e-05` | 1710 | `subv5_D5_to_C5` | [code_3_855.csv](records/d3/code_3_855.csv) | Henry Cohn, 2026. |
| 3 | 856 | Yes | Yes | `0.991943660769` | `0.991927531478` | `+1.613e-05` | 1710 | `C5_0` | [code_3_856.csv](records/d3/code_3_856.csv) | Henry Cohn, 2026. |
| 3 | 857 | Yes | Yes | `0.991954916526` | `0.991933912512` | `+2.100e-05` | 1710 | `D5_0` | [code_3_857.csv](records/d3/code_3_857.csv) | Chance Kremer, 2026. |
| 3 | 860 | Yes | Yes | `0.991980761948` | `0.991980270310` | `+4.916e-07` | 1700 | `D5_0` | [code_3_860.csv](records/d3/code_3_860.csv) | Chance Kremer, 2026. |
| 3 | 861 | Yes | Yes | `0.991990444780` | `0.991989945434` | `+4.993e-07` | 1710 | `r4_C5_1` | [code_3_861.csv](records/d3/code_3_861.csv) | Chance Kremer, 2026. |
| 3 | 863 | Yes | Yes | `0.992015794078` | `0.992005478436` | `+1.032e-05` | 1660 | `r2subv5_D3_to_C3+final_polish` | [code_3_863.csv](records/d3/code_3_863.csv) | Chance Kremer, 2026. |
| 3 | 864 | Yes | Yes | `0.992021349035` | `0.992019489525` | `+1.860e-06` | 1725 | `r2subv5_D3_to_C3` | [code_3_864.csv](records/d3/code_3_864.csv) | Chance Kremer, 2026. |
| 3 | 865 | Yes | Yes | `0.992032597822` | `0.992023775671` | `+8.822e-06` | 1715 | `subv5_D5_to_C5` | [code_3_865.csv](records/d3/code_3_865.csv) | Chance Kremer, 2026. |
| 3 | 866 | Yes | Yes | `0.992037998828` | `0.992037844747` | `+1.541e-07` | 1699 | `r2subv5_D3_to_C3+final_polish` | [code_3_866.csv](records/d3/code_3_866.csv) | Chance Kremer, 2026. |
| 3 | 867 | Yes | Yes | `0.992046001829` | `0.992044773056` | `+1.229e-06` | 1710 | `C5_0_s2` | [code_3_867.csv](records/d3/code_3_867.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 3 | 877 | Yes | Yes | `0.992132588256` | `0.992132317219` | `+2.710e-07` | 1750 | `r2_C5_0` | [code_3_877.csv](records/d3/code_3_877.csv) | Chance Kremer, 2026. |
| 3 | 878 | Yes | Yes | `0.992145106675` | `0.992137399384` | `+7.707e-06` | 1752 | `S6_0` | [code_3_878.csv](records/d3/code_3_878.csv) | Chance Kremer, 2026. |
| 3 | 880 | Yes | Yes | `0.992154991765` | `0.992154311841` | `+6.799e-07` | 1765 | `D5_0_s2` | [code_3_880.csv](records/d3/code_3_880.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 3 | 888 | Yes | Yes | `0.992228744031` | `0.992225965478` | `+2.779e-06` | 1770 | `r2subv5_D3_to_C3` | [code_3_888.csv](records/d3/code_3_888.csv) | Chance Kremer, 2026. |
| 3 | 890 | Yes | Yes | `0.992253319014` | `0.992247325789` | `+5.993e-06` | 1770 | `subv5_D5_to_C5` | [code_3_890.csv](records/d3/code_3_890.csv) | Chance Kremer, 2026. |
| 3 | 891 | No | Yes | `0.992261752389` | `0.992259466632` | `+2.286e-06` | 1753 | `delete_1_from_N892` | [code_3_891.csv](records/d3/code_3_891.csv) | Chance Kremer, 2026. |
| 3 | 892 | Yes | Yes | `0.992268093021` | `0.992259466632` | `+8.626e-06` | 1758 | `T_0` | [code_3_892.csv](records/d3/code_3_892.csv) | Chance Kremer, 2026. |
| 3 | 893 | Yes | Yes | `0.992280157909` | `0.992276256372` | `+3.902e-06` | 1767 | `subv5_D3_to_C3` | [code_3_893.csv](records/d3/code_3_893.csv) | Chance Kremer, 2026. |
| 3 | 894 | Yes | Yes | `0.992287363230` | `0.992284248424` | `+3.115e-06` | 1788 | `colab_D3_0` | [code_3_894.csv](records/d3/code_3_894.csv) | Chance Kremer, 2026. |
| 3 | 895 | Yes | Yes | `0.992298186866` | `0.992297117441` | `+1.069e-06` | 1780 | `r3u_C5_0` | [code_3_895.csv](records/d3/code_3_895.csv) | Chance Kremer, 2026. |
| 3 | 896 | Yes | Yes | `0.992306694148` | `0.992301550487` | `+5.144e-06` | 1776 | `D3_0_s2` | [code_3_896.csv](records/d3/code_3_896.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 3 | 897 | Yes | Yes | `0.992313274575` | `0.992308413226` | `+4.861e-06` | 1791 | `r2subv5_D3_to_C3` | [code_3_897.csv](records/d3/code_3_897.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 3 | 899 | Yes | Yes | `0.992321869088` | `0.992319445055` | `+2.424e-06` | 1761 | `subv5_D3_to_C3` | [code_3_899.csv](records/d3/code_3_899.csv) | Chance Kremer, 2026. |
| 3 | 906 | Yes | Yes | `0.992385013409` | `0.992378596710` | `+6.417e-06` | 1803 | `r2subv5_D3_to_C3` | [code_3_906.csv](records/d3/code_3_906.csv) | Junsik Back, 2026. |
| 3 | 918 | Yes | Yes | `0.992475462145` | `0.992475426278` | `+3.587e-08` | 1824 | `subv5_D3_to_C3` | [code_3_918.csv](records/d3/code_3_918.csv) | Chance Kremer, 2026. |
| 3 | 921 | Yes | Yes | `0.992506259076` | `0.992502720629` | `+3.538e-06` | 1827 | `r2subv5_D3_to_C3` | [code_3_921.csv](records/d3/code_3_921.csv) | Chance Kremer, 2026. |
| 3 | 922 | Yes | Yes | `0.992511523677` | `0.992511444545` | `+7.913e-08` | 1838 | `r2rel_T` | [code_3_922.csv](records/d3/code_3_922.csv) | Junsik Back, 2026. |
| 3 | 926 | Yes | Yes | `0.992544690641` | `0.992540839202` | `+3.851e-06` | 1817 | `S6_0+final_polish` | [code_3_926.csv](records/d3/code_3_926.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 3 | 930 | Yes | Yes | `0.992577871587` | `0.992577601958` | `+2.696e-07` | 1863 | `r2subv5_D3_to_C3` | [code_3_930.csv](records/d3/code_3_930.csv) | Junsik Back, 2026. |
| 3 | 931 | Yes | Yes | `0.992589702238` | `0.992588475659` | `+1.227e-06` | 1845 | `r2_C5_1` | [code_3_931.csv](records/d3/code_3_931.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 3 | 932 | Yes | Yes | `0.992597613334` | `0.992596042405` | `+1.571e-06` | 1845 | `subv5_D5_to_C5` | [code_3_932.csv](records/d3/code_3_932.csv) | Chance Kremer, 2026. |
| 3 | 933 | Yes | Yes | `0.992603014438` | `0.992601505835` | `+1.509e-06` | 1851 | `r2subv5_D3_to_C3` | [code_3_933.csv](records/d3/code_3_933.csv) | Chance Kremer, 2026. |
| 3 | 935 | Yes | Yes | `0.992618493440` | `0.992616493361` | `+2.000e-06` | 1827 | `colab_D3_0` | [code_3_935.csv](records/d3/code_3_935.csv) | Chance Kremer, 2026. |
| 3 | 936 | Yes | Yes | `0.992621964688` | `0.992619255573` | `+2.709e-06` | 1848 | `r2subv5_S6_to_C3` | [code_3_936.csv](records/d3/code_3_936.csv) | Gabriel Söderhäll, 2026. |
| 3 | 937 | No | Yes | `0.992633086379` | `0.992628555603` | `+4.531e-06` | 1831 | `delete_1_from_N938` | [code_3_937.csv](records/d3/code_3_937.csv) | Chance Kremer, 2026. |
| 3 | 938 | Yes | Yes | `0.992642303676` | `0.992628555603` | `+1.375e-05` | 1836 | `subv5_S6_to_C3` | [code_3_938.csv](records/d3/code_3_938.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 3 | 941 | Yes | Yes | `0.992665151042` | `0.992656043514` | `+9.108e-06` | 1872 | `r2subv5_D3_to_C3` | [code_3_941.csv](records/d3/code_3_941.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 3 | 942 | Yes | Yes | `0.992673693344` | `0.992673074325` | `+6.190e-07` | 1878 | `subv5_S6_to_C3` | [code_3_942.csv](records/d3/code_3_942.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 3 | 944 | Yes | Yes | `0.992686181260` | `0.992683230143` | `+2.951e-06` | 1872 | `r2sub_D3_to_C3` | [code_3_944.csv](records/d3/code_3_944.csv) | Chance Kremer, 2026. |
| 3 | 948 | Yes | Yes | `0.992717606690` | `0.992707866406` | `+9.740e-06` | 1896 | `subv5_S6_to_C3` | [code_3_948.csv](records/d3/code_3_948.csv) | Chance Kremer, 2026. |
| 3 | 950 | Yes | Yes | `0.992733062902` | `0.992728337294` | `+4.726e-06` | 1896 | `S6_0` | [code_3_950.csv](records/d3/code_3_950.csv) | Chance Kremer, 2026. |
| 3 | 951 | Yes | Yes | `0.992740451363` | `0.992739933048` | `+5.183e-07` | 1896 | `r2subv5_D3_to_C3` | [code_3_951.csv](records/d3/code_3_951.csv) | Chance Kremer, 2026. |
| 3 | 953 | Yes | Yes | `0.992754922201` | `0.992750596741` | `+4.325e-06` | 1884 | `r2subv5_D3_to_C3` | [code_3_953.csv](records/d3/code_3_953.csv) | Chance Kremer, 2026. |
| 3 | 954 | Yes | Yes | `0.992764854157` | `0.992761299793` | `+3.554e-06` | 1848 | `subv5_T_to_D2` | [code_3_954.csv](records/d3/code_3_954.csv) | Chance Kremer, 2026. |
| 3 | 956 | No | Yes | `0.992783323814` | `0.992782912149` | `+4.117e-07` | 1903 | `delete_1_from_N957` | [code_3_956.csv](records/d3/code_3_956.csv) | Chance Kremer, 2026. |
| 3 | 957 | Yes | No | `0.992788011740` (958) | `0.992782912149` | `+5.100e-06` | 1908 | `subv5_D3_to_C3` | [code_3_957.csv](records/d3/code_3_957.csv) | Chance Kremer, 2026. |
| 3 | 963 | No | Yes | `0.992830790703` | `0.992827170472` | `+3.620e-06` | 1921 | `delete_1_from_N964` | [code_3_963.csv](records/d3/code_3_963.csv) | Chance Kremer, 2026. |
| 3 | 964 | Yes | Yes | `0.992835160949` | `0.992827170472` | `+7.990e-06` | 1926 | `T_0` | [code_3_964.csv](records/d3/code_3_964.csv) | Chance Kremer, 2026. |
| 3 | 972 | Yes | Yes | `0.992894632787` | `0.992891871251` | `+2.762e-06` | 1941 | `r2subv5_D3_to_C3` | [code_3_972.csv](records/d3/code_3_972.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 3 | 974 | Yes | Yes | `0.992911013274` | `0.992905866088` | `+5.147e-06` | 1923 | `D3_0_s2` | [code_3_974.csv](records/d3/code_3_974.csv) | Chance Kremer, 2026. |
| 3 | 975 | Yes | Yes | `0.992913509313` | `0.992913009488` | `+4.998e-07` | 1911 | `subv5_D3_to_C3` | [code_3_975.csv](records/d3/code_3_975.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 3 | 980 | Yes | Yes | `0.992952134713` | `0.992949431305` | `+2.703e-06` | 1944 | `subv5_D3_to_C3` | [code_3_980.csv](records/d3/code_3_980.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 3 | 981 | Yes | Yes | `0.992959270445` | `0.992958306282` | `+9.642e-07` | 1932 | `r2subv5_D3_to_C3` | [code_3_981.csv](records/d3/code_3_981.csv) | Chance Kremer, 2026. |
| 3 | 982 | Yes | Yes | `0.992963045235` | `0.992963027057` | `+1.818e-08` | 1956 | `subv5_T_to_D2` | [code_3_982.csv](records/d3/code_3_982.csv) | Henry Cohn, 2026. |
| 3 | 988 | Yes | Yes | `0.993006388397` | `0.993003139898` | `+3.248e-06` | 1974 | `subv5_T_to_D2` | [code_3_988.csv](records/d3/code_3_988.csv) | Henry Cohn, 2026. |
| 3 | 989 | Yes | Yes | `0.993015937239` | `0.993014104415` | `+1.833e-06` | 1950 | `r2subv5_D3_to_C3+final_polish` | [code_3_989.csv](records/d3/code_3_989.csv) | Chance Kremer, 2026. |
| 3 | 990 | Yes | Yes | `0.993024275575` | `0.993021399354` | `+2.876e-06` | 1985 | `D5_0` | [code_3_990.csv](records/d3/code_3_990.csv) | Chance Kremer, 2026. |
| 3 | 991 | No | Yes | `0.993032055792` | `0.993030844131` | `+1.212e-06` | 1936 | `delete_1_from_N992` | [code_3_991.csv](records/d3/code_3_991.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 3 | 992 | Yes | Yes | `0.993036305925` | `0.993030844131` | `+5.462e-06` | 1941 | `subv5_D3_to_C3` | [code_3_992.csv](records/d3/code_3_992.csv) | Gabriel Söderhäll, 2026. |
| 3 | 993 | Yes | Yes | `0.993043424475` | `0.993041304709` | `+2.120e-06` | 1965 | `r2subv5_D3_to_C3` | [code_3_993.csv](records/d3/code_3_993.csv) | Chance Kremer, 2026. |
| 3 | 994 | Yes | Yes | `0.993046629068` | `0.993046628810` | `+2.582e-10` | 1968 | `r2subv5_T_to_D2` | [code_3_994.csv](records/d3/code_3_994.csv) | Chance Kremer, 2026. |
| 3 | 995 | Yes | Yes | `0.993053551549` | `0.993053524596` | `+2.695e-08` | 1962 | `colab_sub_D3_C3` | [code_3_995.csv](records/d3/code_3_995.csv) | Chance Kremer, 2026. |
| 3 | 996 | Yes | Yes | `0.993057611160` | `0.993055499085` | `+2.112e-06` | 2004 | `T_0` | [code_3_996.csv](records/d3/code_3_996.csv) | Chance Kremer, 2026. |
| 3 | 997 | Yes | Yes | `0.993068546009` | `0.993067672759` | `+8.733e-07` | 1813 | `r2_C5_0+final_polish` | [code_3_997.csv](records/d3/code_3_997.csv) | Chance Kremer, 2026. |
| 3 | 998 | Yes | Yes | `0.993071810006` | `0.993071634348` | `+1.757e-07` | 1974 | `S6_0_s2` | [code_3_998.csv](records/d3/code_3_998.csv) | Junsik Back, 2026. |
| 3 | 1000 | Yes | Yes | `0.993086380341` | `0.993085938321` | `+4.420e-07` | 1970 | `S10_0` | [code_3_1000.csv](records/d3/code_3_1000.csv) | Chance Kremer, 2026. |
| 3 | 1001 | Yes | Yes | `0.993093891705` | `0.993092455514` | `+1.436e-06` | 1985 | `r2_C5_0` | [code_3_1001.csv](records/d3/code_3_1001.csv) | Chance Kremer, 2026. |
| 3 | 1002 | Yes | Yes | `0.993107839888` | `0.993100991256` | `+6.849e-06` | 1970 | `D5_1` | [code_3_1002.csv](records/d3/code_3_1002.csv) | Chance Kremer, 2026. |
| 3 | 1004 | Yes | Yes | `0.993117302421` | `0.993114766404` | `+2.536e-06` | 1995 | `subv5_D3_to_C3` | [code_3_1004.csv](records/d3/code_3_1004.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 3 | 1005 | Yes | Yes | `0.993121240377` | `0.993119988357` | `+1.252e-06` | 2004 | `r2subv5_D3_to_C3` | [code_3_1005.csv](records/d3/code_3_1005.csv) | Chance Kremer, 2026. |
| 3 | 1006 | Yes | Yes | `0.993126614264` | `0.993125686991` | `+9.273e-07` | 1995 | `r4_C5_1` | [code_3_1006.csv](records/d3/code_3_1006.csv) | Henry Cohn, 2026. |
| 3 | 1008 | Yes | Yes | `0.993135612475` | `0.993132250961` | `+3.362e-06` | 2028 | `gpu_T` | [code_3_1008.csv](records/d3/code_3_1008.csv) | Chance Kremer, 2026. |
| 3 | 1011 | Yes | Yes | `0.993159173887` | `0.993158992911` | `+1.810e-07` | 2010 | `C5_0_s2` | [code_3_1011.csv](records/d3/code_3_1011.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 3 | 1014 | Yes | Yes | `0.993180538541` | `0.993180307368` | `+2.312e-07` | 2019 | `r2subv5_D3_to_C3` | [code_3_1014.csv](records/d3/code_3_1014.csv) | Chance Kremer, 2026. |
| 3 | 1018 | Yes | Yes | `0.993212076018` | `0.993212075893` | `+1.256e-10` | 2012 | `r2subv5_T_to_D2` | [code_3_1018.csv](records/d3/code_3_1018.csv) | Henry Cohn, 2026. |
| 3 | 1019 | Yes | Yes | `0.993219478392` | `0.993216105367` | `+3.373e-06` | 2016 | `r2subv5_D3_to_C3` | [code_3_1019.csv](records/d3/code_3_1019.csv) | Chance Kremer, 2026. |
| 3 | 1020 | Yes | Yes | `0.993225549522` | `0.993223804396` | `+1.745e-06` | 2030 | `D5_1_deep` | [code_3_1020.csv](records/d3/code_3_1020.csv) | Henry Cohn, 2026. |
| 3 | 1021 | Yes | Yes | `0.993231406083` | `0.993229324698` | `+2.081e-06` | 2030 | `C5_1_s2` | [code_3_1021.csv](records/d3/code_3_1021.csv) | Chance Kremer, 2026. |
| 4 | 351 | Yes | Yes | `0.914573481447` | `0.914521967527` | `+5.151e-05` | 1044 | `gpu_r2_L_9_2` | [code_4_351.csv](records/d4/code_4_351.csv) | Chance Kremer, 2026. |
| 4 | 357 | No | Yes | `0.915481714326` | `0.915460082343` | `+2.163e-05` | 1020 | `delete_2_from_N359` | [code_4_357.csv](records/d4/code_4_357.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 4 | 358 | No | Yes | `0.915623929888` | `0.915460082343` | `+1.638e-04` | 1028 | `delete_1_from_N359` | [code_4_358.csv](records/d4/code_4_358.csv) | Chance Kremer, 2026. |
| 4 | 359 | Yes | Yes | `0.915745432507` | `0.915460082343` | `+2.854e-04` | 1036 | `delete_1_from_N360+final_polish` | [code_4_359.csv](records/d4/code_4_359.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 4 | 360 | Yes | Yes | `0.915894986709` | `0.915460090800` | `+4.349e-04` | 40 | `gpu_hopf_m15+final_polish` | [code_4_360.csv](records/d4/code_4_360.csv) | Chance Kremer, 2026. |
| 4 | 429 | No | Yes | `0.925027918440` | `0.925013196791` | `+1.472e-05` | 1237 | `delete_2_from_N431` | [code_4_429.csv](records/d4/code_4_429.csv) | Chance Kremer, 2026, doi:10.5281/zenodo.25018944. |
| 4 | 430 | No | Yes | `0.925142789455` | `0.925013196791` | `+1.296e-04` | 1245 | `delete_1_from_N431` | [code_4_430.csv](records/d4/code_4_430.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 4 | 431 | Yes | Yes | `0.925273303856` | `0.925013196791` | `+2.601e-04` | 1253 | `delete_1_from_N432+final_polish` | [code_4_431.csv](records/d4/code_4_431.csv) | Chance Kremer, 2026. |
| 4 | 432 | Yes | Yes | `0.925422136139` | `0.925014553043` | `+4.076e-04` | 203 | `gpu_L_8_1+final_polish` | [code_4_432.csv](records/d4/code_4_432.csv) | Junsik Back, 2026. |
| 4 | 479 | No | Yes | `0.930397411006` | `0.930395784556` | `+1.626e-06` | 1524 | `delete_1_from_N480` | [code_4_479.csv](records/d4/code_4_479.csv) | Chance Kremer, 2026. |
| 4 | 480 | Yes | Yes | `0.930521802442` | `0.930395784556` | `+1.260e-04` | 1536 | `Q8` | [code_4_480.csv](records/d4/code_4_480.csv) | Chance Kremer, 2026. |
| 4 | 505 | No | Yes | `0.932626284821` | `0.932472229405` | `+1.541e-04` | 1655 | `delete_5_from_N510` | [code_4_505.csv](records/d4/code_4_505.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 4 | 506 | No | Yes | `0.932681455126` | `0.932472229405` | `+2.092e-04` | 1664 | `delete_4_from_N510` | [code_4_506.csv](records/d4/code_4_506.csv) | Chance Kremer, 2026. |
| 4 | 507 | No | Yes | `0.932779499988` | `0.932472229405` | `+3.073e-04` | 1673 | `delete_3_from_N510` | [code_4_507.csv](records/d4/code_4_507.csv) | Junsik Back, 2026. |
| 4 | 508 | No | Yes | `0.932857164580` | `0.932472229405` | `+3.849e-04` | 1682 | `delete_2_from_N510` | [code_4_508.csv](records/d4/code_4_508.csv) | Chance Kremer, 2026. |
| 4 | 509 | No | Yes | `0.932946323892` | `0.932472229405` | `+4.741e-04` | 1691 | `delete_1_from_N510` | [code_4_509.csv](records/d4/code_4_509.csv) | Chance Kremer, 2026. |
| 4 | 510 | Yes | Yes | `0.933027537693` | `0.932472229405` | `+5.553e-04` | 1700 | `gpu_ext_L_17_1` | [code_4_510.csv](records/d4/code_4_510.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 4 | 525 | Yes | Yes | `0.934474107310` | `0.934466341823` | `+7.765e-06` | 1524 | `delete_1_from_N526+final_polish` | [code_4_525.csv](records/d4/code_4_525.csv) | Chance Kremer, 2026. |
| 4 | 526 | Yes | Yes | `0.934596745090` | `0.934466341829` | `+1.304e-04` | 1530 | `delete_1_from_N527` | [code_4_526.csv](records/d4/code_4_526.csv) | Chance Kremer, 2026. |
| 4 | 527 | Yes | Yes | `0.934666806340` | `0.934466341832` | `+2.005e-04` | 1536 | `colab_r2_L_17_1+final_polish` | [code_4_527.csv](records/d4/code_4_527.csv) | Chance Kremer, 2026. |
| 4 | 538 | Yes | Yes | `0.935653718894` | `0.935620239861` | `+3.348e-05` | 16 | `delete_1_from_N539+final_polish` | [code_4_538.csv](records/d4/code_4_538.csv) | Chance Kremer, 2026. |
| 4 | 539 | Yes | Yes | `0.935719607612` | `0.935620242926` | `+9.936e-05` | 2 | `gpu_hcasc_prev_f544+final_polish` | [code_4_539.csv](records/d4/code_4_539.csv) | Chance Kremer, 2026. |
| 4 | 540 | No | Yes | `0.935781463505` | `0.935757764585` | `+2.370e-05` | 1549 | `delete_4_from_N544` | [code_4_540.csv](records/d4/code_4_540.csv) | Chance Kremer, 2026. |
| 4 | 541 | No | Yes | `0.935856724073` | `0.935757764585` | `+9.896e-05` | 1557 | `delete_3_from_N544` | [code_4_541.csv](records/d4/code_4_541.csv) | Chance Kremer, 2026. |
| 4 | 542 | No | Yes | `0.935920387111` | `0.935757764585` | `+1.626e-04` | 1565 | `delete_2_from_N544` | [code_4_542.csv](records/d4/code_4_542.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 4 | 543 | No | Yes | `0.935996989605` | `0.935757764585` | `+2.392e-04` | 1573 | `delete_1_from_N544` | [code_4_543.csv](records/d4/code_4_543.csv) | Chance Kremer, 2026. |
| 4 | 544 | Yes | Yes | `0.936091729350` | `0.935757764585` | `+3.340e-04` | 1581 | `gpu_ext_L_17_1` | [code_4_544.csv](records/d4/code_4_544.csv) | Chance Kremer, 2026. |
| 4 | 594 | Yes | Yes | `0.939671355327` | `0.939651864182` | `+1.949e-05` | 1737 | `gpu_r2_L_9_1` | [code_4_594.csv](records/d4/code_4_594.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 4 | 608 | No | Yes | `0.940514491231` | `0.940465338558` | `+4.915e-05` | 1777 | `delete_4_from_N612` | [code_4_608.csv](records/d4/code_4_608.csv) | Chance Kremer, 2026. |
| 4 | 609 | No | Yes | `0.940589742779` | `0.940465338558` | `+1.244e-04` | 1785 | `delete_3_from_N612` | [code_4_609.csv](records/d4/code_4_609.csv) | Chance Kremer, 2026. |
| 4 | 610 | No | Yes | `0.940622844124` | `0.940465338558` | `+1.575e-04` | 1793 | `delete_2_from_N612` | [code_4_610.csv](records/d4/code_4_610.csv) | Chance Kremer, 2026. |
| 4 | 611 | No | Yes | `0.940667732701` | `0.940465338558` | `+2.024e-04` | 1801 | `delete_1_from_N612` | [code_4_611.csv](records/d4/code_4_611.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 4 | 612 | Yes | Yes | `0.940701593881` | `0.940465338558` | `+2.363e-04` | 1809 | `gpu_L_9_1` | [code_4_612.csv](records/d4/code_4_612.csv) | Chance Kremer, 2026. |
| 4 | 627 | No | Yes | `0.941861090000` | `0.941774138143` | `+8.695e-05` | 1836 | `delete_3_from_N630` | [code_4_627.csv](records/d4/code_4_627.csv) | Chance Kremer, 2026, doi:10.5281/zenodo.25018944. |
| 4 | 628 | No | Yes | `0.941898265816` | `0.941774138143` | `+1.241e-04` | 1845 | `delete_2_from_N630` | [code_4_628.csv](records/d4/code_4_628.csv) | Junsik Back, 2026. |
| 4 | 629 | No | Yes | `0.941959350805` | `0.941774138143` | `+1.852e-04` | 1854 | `delete_1_from_N630` | [code_4_629.csv](records/d4/code_4_629.csv) | Chance Kremer, 2026. |
| 4 | 630 | Yes | Yes | `0.941989524628` | `0.941774138143` | `+2.154e-04` | 1863 | `gpu_r2_L_9_1` | [code_4_630.csv](records/d4/code_4_630.csv) | Chance Kremer, 2026. |
| 4 | 648 | Yes | Yes | `0.942910861673` | `0.942883450571` | `+2.741e-05` | 1929 | `gpu_r2_L_9_1+final_polish` | [code_4_648.csv](records/d4/code_4_648.csv) | Chance Kremer, 2026. |
| 4 | 701 | No | Yes | `0.945819452655` | `0.945817067805` | `+2.385e-06` | 699 | `delete_2_from_N703` | [code_4_701.csv](records/d4/code_4_701.csv) | Chance Kremer, 2026. |
| 4 | 702 | No | Yes | `0.945874132752` | `0.945817067805` | `+5.706e-05` | 701 | `delete_1_from_N703` | [code_4_702.csv](records/d4/code_4_702.csv) | Chance Kremer, 2026. |
| 4 | 703 | Yes | Yes | `0.945933053195` | `0.945817067805` | `+1.160e-04` | 703 | `gpu_ext_L_19_1+twist_m19+final_polish` | [code_4_703.csv](records/d4/code_4_703.csv) | Chance Kremer, 2026. |
| 4 | 711 | No | Yes | `0.946367384532` | `0.946355805548` | `+1.158e-05` | 2010 | `delete_11_from_N722` | [code_4_711.csv](records/d4/code_4_711.csv) | Chance Kremer, 2026. |
| 4 | 712 | No | Yes | `0.946413137440` | `0.946355805548` | `+5.733e-05` | 2019 | `delete_10_from_N722` | [code_4_712.csv](records/d4/code_4_712.csv) | Chance Kremer, 2026. |
| 4 | 713 | No | Yes | `0.946461756339` | `0.946355805548` | `+1.060e-04` | 2028 | `delete_9_from_N722` | [code_4_713.csv](records/d4/code_4_713.csv) | Chance Kremer, 2026. |
| 4 | 714 | No | Yes | `0.946531661220` | `0.946355805548` | `+1.759e-04` | 2037 | `delete_8_from_N722` | [code_4_714.csv](records/d4/code_4_714.csv) | Chance Kremer, 2026. |
| 4 | 715 | No | Yes | `0.946554272228` | `0.946355805548` | `+1.985e-04` | 2046 | `delete_7_from_N722` | [code_4_715.csv](records/d4/code_4_715.csv) | Chance Kremer, 2026. |
| 4 | 716 | No | Yes | `0.946616144789` | `0.946355805548` | `+2.603e-04` | 2055 | `delete_6_from_N722` | [code_4_716.csv](records/d4/code_4_716.csv) | Chance Kremer, 2026. |
| 4 | 717 | No | Yes | `0.946636471523` | `0.946355805548` | `+2.807e-04` | 2064 | `delete_5_from_N722` | [code_4_717.csv](records/d4/code_4_717.csv) | Antoine Jay, 2026. |
| 4 | 718 | No | Yes | `0.946676994539` | `0.946355805548` | `+3.212e-04` | 2073 | `delete_4_from_N722` | [code_4_718.csv](records/d4/code_4_718.csv) | Chance Kremer, 2026. |
| 4 | 719 | No | Yes | `0.946726550222` | `0.946355805548` | `+3.707e-04` | 2082 | `delete_3_from_N722` | [code_4_719.csv](records/d4/code_4_719.csv) | Chance Kremer, 2026. |
| 4 | 720 | No | Yes | `0.946757244503` | `0.946355805548` | `+4.014e-04` | 2091 | `delete_2_from_N722` | [code_4_720.csv](records/d4/code_4_720.csv) | Chance Kremer, 2026, doi:10.5281/zenodo.25018944. |
| 4 | 721 | No | Yes | `0.946813860985` | `0.946355805548` | `+4.581e-04` | 2100 | `delete_1_from_N722` | [code_4_721.csv](records/d4/code_4_721.csv) | Chance Kremer, 2026. |
| 4 | 722 | Yes | Yes | `0.946860821648` | `0.946355805548` | `+5.050e-04` | 2109 | `gpu_ext_L_19_1` | [code_4_722.csv](records/d4/code_4_722.csv) | Chance Kremer, 2026. |
| 4 | 735 | Yes | Yes | `0.947373406345` | `0.947355487825` | `+1.792e-05` | 2160 | `delete_2_from_N737+final_polish` | [code_4_735.csv](records/d4/code_4_735.csv) | Chance Kremer, 2026. |
| 4 | 736 | No | Yes | `0.947423095533` | `0.947355487827` | `+6.761e-05` | 2165 | `delete_1_from_N737` | [code_4_736.csv](records/d4/code_4_736.csv) | Chance Kremer, 2026. |
| 4 | 737 | Yes | Yes | `0.947454144799` | `0.947355487827` | `+9.866e-05` | 2169 | `delete_2_from_N739` | [code_4_737.csv](records/d4/code_4_737.csv) | Chance Kremer, 2026. |
| 4 | 738 | No | Yes | `0.947508434892` | `0.947355487828` | `+1.529e-04` | 2174 | `delete_1_from_N739` | [code_4_738.csv](records/d4/code_4_738.csv) | Chance Kremer, 2026. |
| 4 | 739 | Yes | Yes | `0.947571026048` | `0.947355487828` | `+2.155e-04` | 2182 | `delete_1_from_N740` | [code_4_739.csv](records/d4/code_4_739.csv) | Chance Kremer, 2026, doi:10.5281/zenodo.25018944. |
| 4 | 740 | Yes | Yes | `0.947619679280` | `0.947355487831` | `+2.642e-04` | 2187 | `delete_1_from_N741` | [code_4_740.csv](records/d4/code_4_740.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 4 | 741 | Yes | Yes | `0.947680457903` | `0.947355487835` | `+3.250e-04` | 2192 | `gpu_ext_L_19_1+final_polish` | [code_4_741.csv](records/d4/code_4_741.csv) | Chance Kremer, 2026. |
| 4 | 753 | No | Yes | `0.948203439704` | `0.948199792169` | `+3.648e-06` | 2160 | `delete_7_from_N760` | [code_4_753.csv](records/d4/code_4_753.csv) | Chance Kremer, 2026. |
| 4 | 754 | No | Yes | `0.948238831536` | `0.948199792169` | `+3.904e-05` | 2169 | `delete_6_from_N760` | [code_4_754.csv](records/d4/code_4_754.csv) | Chance Kremer, 2026, doi:10.5281/zenodo.25018944. |
| 4 | 755 | No | Yes | `0.948289990499` | `0.948199792169` | `+9.020e-05` | 2178 | `delete_5_from_N760` | [code_4_755.csv](records/d4/code_4_755.csv) | Chance Kremer, 2026. |
| 4 | 756 | No | Yes | `0.948336477256` | `0.948199792169` | `+1.367e-04` | 2187 | `delete_4_from_N760` | [code_4_756.csv](records/d4/code_4_756.csv) | Chance Kremer, 2026. |
| 4 | 757 | No | Yes | `0.948368644586` | `0.948199792169` | `+1.689e-04` | 2196 | `delete_3_from_N760` | [code_4_757.csv](records/d4/code_4_757.csv) | Chance Kremer, 2026. |
| 4 | 758 | No | Yes | `0.948410492108` | `0.948199792169` | `+2.107e-04` | 2205 | `delete_2_from_N760` | [code_4_758.csv](records/d4/code_4_758.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 4 | 759 | No | Yes | `0.948474066977` | `0.948199792169` | `+2.743e-04` | 2214 | `delete_1_from_N760` | [code_4_759.csv](records/d4/code_4_759.csv) | Chance Kremer, 2026, doi:10.5281/zenodo.25018944. |
| 4 | 760 | Yes | Yes | `0.948507986846` | `0.948199792169` | `+3.082e-04` | 2223 | `gpu_hopf_m19` | [code_4_760.csv](records/d4/code_4_760.csv) | Chance Kremer, 2026. |
| 4 | 832 | Yes | Yes | `0.950726705356` | `0.950718250447` | `+8.455e-06` | 2376 | `gpu_Q8` | [code_4_832.csv](records/d4/code_4_832.csv) | Chance Kremer, 2026, doi:10.5281/zenodo.25018944. |
| 4 | 838 | No | Yes | `0.950778771259` | `0.950765322137` | `+1.345e-05` | 2482 | `delete_2_from_N840` | [code_4_838.csv](records/d4/code_4_838.csv) | Chance Kremer, 2026, doi:10.5281/zenodo.25018944. |
| 4 | 839 | No | Yes | `0.950783133872` | `0.950765322137` | `+1.781e-05` | 2493 | `delete_1_from_N840` | [code_4_839.csv](records/d4/code_4_839.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 4 | 840 | Yes | Yes | `0.950788483841` | `0.950765322137` | `+2.316e-05` | 2504 | `colab_Q8` | [code_4_840.csv](records/d4/code_4_840.csv) | Chance Kremer, 2026. |
| 4 | 859 | Yes | Yes | `0.952050747876` | `0.951981222992` | `+6.952e-05` | 2496 | `delete_1_from_N860` | [code_4_859.csv](records/d4/code_4_859.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 4 | 860 | Yes | Yes | `0.952113390905` | `0.951981222993` | `+1.322e-04` | 2502 | `gpu_L_10_1+final_polish` | [code_4_860.csv](records/d4/code_4_860.csv) | Chance Kremer, 2026, doi:10.5281/zenodo.25018944. |
| 4 | 961 | No | Yes | `0.955741492292` | `0.955723483119` | `+1.801e-05` | 2795 | `delete_5_from_N966` | [code_4_961.csv](records/d4/code_4_961.csv) | Chance Kremer, 2026. |
| 4 | 962 | No | Yes | `0.955777348280` | `0.955723483119` | `+5.387e-05` | 2803 | `delete_4_from_N966` | [code_4_962.csv](records/d4/code_4_962.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 4 | 963 | No | Yes | `0.955820921811` | `0.955723483119` | `+9.744e-05` | 2811 | `delete_3_from_N966` | [code_4_963.csv](records/d4/code_4_963.csv) | Chance Kremer, 2026, doi:10.5281/zenodo.25018944. |
| 4 | 964 | No | Yes | `0.955856812250` | `0.955723483119` | `+1.333e-04` | 2819 | `delete_2_from_N966` | [code_4_964.csv](records/d4/code_4_964.csv) | Chance Kremer, 2026. |
| 4 | 965 | No | Yes | `0.955903596447` | `0.955723483119` | `+1.801e-04` | 2827 | `delete_1_from_N966` | [code_4_965.csv](records/d4/code_4_965.csv) | Chance Kremer, 2026, doi:10.5281/zenodo.25018944. |
| 4 | 966 | Yes | Yes | `0.955961918072` | `0.955723483119` | `+2.384e-04` | 2835 | `gpu_ext_L_21_1` | [code_4_966.csv](records/d4/code_4_966.csv) | Chance Kremer, 2026. |
| 4 | 982 | No | Yes | `0.956411823247` | `0.956399833385` | `+1.199e-05` | 2811 | `delete_5_from_N987` | [code_4_982.csv](records/d4/code_4_982.csv) | Chance Kremer, 2026. |
| 4 | 983 | No | Yes | `0.956427399729` | `0.956399833385` | `+2.757e-05` | 2820 | `delete_4_from_N987` | [code_4_983.csv](records/d4/code_4_983.csv) | Chance Kremer, 2026. |
| 4 | 984 | No | Yes | `0.956456509297` | `0.956399833385` | `+5.668e-05` | 2829 | `delete_3_from_N987` | [code_4_984.csv](records/d4/code_4_984.csv) | Chance Kremer, 2026. |
| 4 | 985 | No | Yes | `0.956479139473` | `0.956399833385` | `+7.931e-05` | 2838 | `delete_2_from_N987` | [code_4_985.csv](records/d4/code_4_985.csv) | Chance Kremer, 2026. |
| 4 | 986 | No | Yes | `0.956535696244` | `0.956399833385` | `+1.359e-04` | 2847 | `delete_1_from_N987` | [code_4_986.csv](records/d4/code_4_986.csv) | Chance Kremer, 2026. |
| 4 | 987 | Yes | Yes | `0.956566261443` | `0.956399833385` | `+1.664e-04` | 2856 | `gpu_ext_L_21_1` | [code_4_987.csv](records/d4/code_4_987.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 4 | 1004 | No | Yes | `0.957043373695` | `0.957024332007` | `+1.904e-05` | 2954 | `delete_4_from_N1008` | [code_4_1004.csv](records/d4/code_4_1004.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 4 | 1005 | No | Yes | `0.957067716594` | `0.957024332007` | `+4.338e-05` | 2961 | `delete_3_from_N1008` | [code_4_1005.csv](records/d4/code_4_1005.csv) | Chance Kremer, 2026, doi:10.5281/zenodo.25018944. |
| 4 | 1006 | No | Yes | `0.957096527942` | `0.957024332007` | `+7.220e-05` | 2968 | `delete_2_from_N1008` | [code_4_1006.csv](records/d4/code_4_1006.csv) | Chance Kremer, 2026. |
| 4 | 1007 | No | Yes | `0.957137430942` | `0.957024332007` | `+1.131e-04` | 2975 | `delete_1_from_N1008` | [code_4_1007.csv](records/d4/code_4_1007.csv) | Chance Kremer, 2026. |
| 4 | 1008 | Yes | Yes | `0.957158780042` | `0.957024332007` | `+1.344e-04` | 2982 | `gpu_ext_L_21_1` | [code_4_1008.csv](records/d4/code_4_1008.csv) | Chance Kremer, 2026. |
| 5 | 221 | No | Yes | `0.785625962979` | `0.785506372584` | `+1.196e-04` | 1068 | `delete_1_from_N222` | [code_5_221.csv](records/d5/code_5_221.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 5 | 222 | Yes | Yes | `0.785982471319` | `0.785506372584` | `+4.761e-04` | 1080 | `colab_hopf_m6` | [code_5_222.csv](records/d5/code_5_222.csv) | Chance Kremer, 2026. |
| 5 | 569 | Yes | Yes | `0.867513046914` | `0.867440357632` | `+7.269e-05` | 2248 | `delete_1_from_N570` | [code_5_569.csv](records/d5/code_5_569.csv) | Chance Kremer, 2026. |
| 5 | 570 | Yes | Yes | `0.867627813501` | `0.867440357634` | `+1.875e-04` | 2256 | `colab_hopf_m10+final_polish` | [code_5_570.csv](records/d5/code_5_570.csv) | Chance Kremer, 2026. |
| 5 | 729 | No | Yes | `0.882549348467` | `0.882322997450` | `+2.264e-04` | 2907 | `delete_3_from_N732` | [code_5_729.csv](records/d5/code_5_729.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 5 | 730 | No | Yes | `0.882581777524` | `0.882322997450` | `+2.588e-04` | 2922 | `delete_2_from_N732` | [code_5_730.csv](records/d5/code_5_730.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 5 | 731 | No | Yes | `0.882599397471` | `0.882322997450` | `+2.764e-04` | 2937 | `delete_1_from_N732` | [code_5_731.csv](records/d5/code_5_731.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 5 | 732 | Yes | Yes | `0.882609415877` | `0.882322997450` | `+2.864e-04` | 2952 | `colab_hopf_m12` | [code_5_732.csv](records/d5/code_5_732.csv) | Chance Kremer, 2026. |
| 5 | 733 | No | Yes | `0.882671360413` | `0.882454721187` | `+2.166e-04` | 3176 | `delete_11_from_N744` | [code_5_733.csv](records/d5/code_5_733.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 5 | 734 | No | Yes | `0.882675197852` | `0.882454721187` | `+2.205e-04` | 3190 | `delete_10_from_N744` | [code_5_734.csv](records/d5/code_5_734.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 5 | 735 | No | Yes | `0.882796449314` | `0.882454721187` | `+3.417e-04` | 3204 | `delete_9_from_N744` | [code_5_735.csv](records/d5/code_5_735.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 5 | 736 | No | Yes | `0.882806132726` | `0.882454721187` | `+3.514e-04` | 3218 | `delete_8_from_N744` | [code_5_736.csv](records/d5/code_5_736.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 5 | 737 | No | Yes | `0.882809661756` | `0.882454721187` | `+3.549e-04` | 3232 | `delete_7_from_N744` | [code_5_737.csv](records/d5/code_5_737.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 5 | 738 | No | Yes | `0.882839781721` | `0.882454721187` | `+3.851e-04` | 3246 | `delete_6_from_N744` | [code_5_738.csv](records/d5/code_5_738.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 5 | 739 | No | Yes | `0.882900977301` | `0.882454721187` | `+4.463e-04` | 3261 | `delete_5_from_N744` | [code_5_739.csv](records/d5/code_5_739.csv) | Chance Kremer, 2026. |
| 5 | 740 | No | Yes | `0.882950426328` | `0.882454721187` | `+4.957e-04` | 3276 | `delete_4_from_N744` | [code_5_740.csv](records/d5/code_5_740.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 5 | 741 | No | Yes | `0.882977360885` | `0.882454721187` | `+5.226e-04` | 3291 | `delete_3_from_N744` | [code_5_741.csv](records/d5/code_5_741.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 5 | 742 | No | Yes | `0.882986755567` | `0.882454721187` | `+5.320e-04` | 3306 | `delete_2_from_N744` | [code_5_742.csv](records/d5/code_5_742.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 5 | 743 | No | Yes | `0.883012157262` | `0.882454721187` | `+5.574e-04` | 3321 | `delete_1_from_N744` | [code_5_743.csv](records/d5/code_5_743.csv) | Chance Kremer, 2026. |
| 5 | 744 | Yes | Yes | `0.883024699260` | `0.882454721187` | `+5.700e-04` | 3336 | `colab_hopf_m12` | [code_5_744.csv](records/d5/code_5_744.csv) | Chance Kremer, 2026. |
| 5 | 779 | No | Yes | `0.886100148003` | `0.886019733969` | `+8.041e-05` | 3070 | `delete_1_from_N780` | [code_5_779.csv](records/d5/code_5_779.csv) | Chance Kremer, 2026. |
| 5 | 780 | Yes | Yes | `0.886111492113` | `0.886019733969` | `+9.176e-05` | 3084 | `colab_hopf_m12` | [code_5_780.csv](records/d5/code_5_780.csv) | Chance Kremer, 2026. |
| 5 | 792 | Yes | Yes | `0.887014242900` | `0.887005193793` | `+9.049e-06` | 3132 | `colab_hopf_m12` | [code_5_792.csv](records/d5/code_5_792.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 5 | 798 | No | Yes | `0.887647761330` | `0.887631121594` | `+1.664e-05` | 3066 | `delete_6_from_N804` | [code_5_798.csv](records/d5/code_5_798.csv) | Chance Kremer, 2026. |
| 5 | 799 | No | Yes | `0.887783238525` | `0.887631121594` | `+1.521e-04` | 3081 | `delete_5_from_N804` | [code_5_799.csv](records/d5/code_5_799.csv) | Chance Kremer, 2026. |
| 5 | 800 | No | Yes | `0.887877052423` | `0.887631121594` | `+2.459e-04` | 3096 | `delete_4_from_N804` | [code_5_800.csv](records/d5/code_5_800.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 5 | 801 | No | Yes | `0.887963538414` | `0.887631121594` | `+3.324e-04` | 3111 | `delete_3_from_N804` | [code_5_801.csv](records/d5/code_5_801.csv) | Chance Kremer, 2026. |
| 5 | 802 | No | Yes | `0.888102929666` | `0.887631121594` | `+4.718e-04` | 3126 | `delete_2_from_N804` | [code_5_802.csv](records/d5/code_5_802.csv) | Chance Kremer, 2026. |
| 5 | 803 | No | Yes | `0.888177547455` | `0.887631121594` | `+5.464e-04` | 3141 | `delete_1_from_N804` | [code_5_803.csv](records/d5/code_5_803.csv) | Chance Kremer, 2026. |
| 5 | 804 | Yes | Yes | `0.888235392500` | `0.887631121594` | `+6.043e-04` | 3156 | `colab_hopf_m12` | [code_5_804.csv](records/d5/code_5_804.csv) | Chance Kremer, 2026. |
| 5 | 805 | Yes | Yes | `0.888303959478` | `0.888205663054` | `+9.830e-05` | 3156 | `delete_1_from_N806` | [code_5_805.csv](records/d5/code_5_805.csv) | Chance Kremer, 2026. |
| 5 | 806 | Yes | Yes | `0.888386100919` | `0.888205663055` | `+1.804e-04` | 3162 | `delete_2_from_N808` | [code_5_806.csv](records/d5/code_5_806.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 5 | 807 | No | Yes | `0.888487457423` | `0.888205663056` | `+2.818e-04` | 3169 | `delete_1_from_N808` | [code_5_807.csv](records/d5/code_5_807.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 5 | 808 | Yes | Yes | `0.888570136663` | `0.888205663056` | `+3.645e-04` | 3178 | `delete_2_from_N810` | [code_5_808.csv](records/d5/code_5_808.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 5 | 809 | No | Yes | `0.888607263242` | `0.888205663057` | `+4.016e-04` | 3186 | `delete_1_from_N810` | [code_5_809.csv](records/d5/code_5_809.csv) | Chance Kremer, 2026. |
| 5 | 810 | Yes | Yes | `0.888651381173` | `0.888205663057` | `+4.457e-04` | 3197 | `delete_2_from_N812` | [code_5_810.csv](records/d5/code_5_810.csv) | Chance Kremer, 2026. |
| 5 | 811 | No | Yes | `0.888664779799` | `0.888205663060` | `+4.591e-04` | 3206 | `delete_1_from_N812` | [code_5_811.csv](records/d5/code_5_811.csv) | Chance Kremer, 2026. |
| 5 | 812 | Yes | Yes | `0.888799492240` | `0.888205663060` | `+5.938e-04` | 3211 | `delete_2_from_N814` | [code_5_812.csv](records/d5/code_5_812.csv) | Chance Kremer, 2026. |
| 5 | 813 | No | Yes | `0.888920346831` | `0.888205663066` | `+7.147e-04` | 3219 | `delete_1_from_N814` | [code_5_813.csv](records/d5/code_5_813.csv) | Chance Kremer, 2026. |
| 5 | 814 | Yes | Yes | `0.888963856438` | `0.888205663066` | `+7.582e-04` | 3225 | `delete_2_from_N816` | [code_5_814.csv](records/d5/code_5_814.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 5 | 815 | No | Yes | `0.888988010492` | `0.888205663072` | `+7.823e-04` | 3230 | `delete_1_from_N816` | [code_5_815.csv](records/d5/code_5_815.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 5 | 816 | Yes | Yes | `0.889019731830` | `0.888205663072` | `+8.141e-04` | 3236 | `colab_hopf_m12+final_polish` | [code_5_816.csv](records/d5/code_5_816.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 5 | 817 | No | Yes | `0.889085830086` | `0.889070822051` | `+1.501e-05` | 3096 | `delete_11_from_N828` | [code_5_817.csv](records/d5/code_5_817.csv) | Chance Kremer, 2026. |
| 5 | 818 | No | Yes | `0.889095928624` | `0.889070822051` | `+2.511e-05` | 3108 | `delete_10_from_N828` | [code_5_818.csv](records/d5/code_5_818.csv) | Chance Kremer, 2026. |
| 5 | 819 | No | Yes | `0.889117321493` | `0.889070822051` | `+4.650e-05` | 3120 | `delete_9_from_N828` | [code_5_819.csv](records/d5/code_5_819.csv) | Chance Kremer, 2026. |
| 5 | 820 | No | Yes | `0.889293639661` | `0.889070822051` | `+2.228e-04` | 3132 | `delete_8_from_N828` | [code_5_820.csv](records/d5/code_5_820.csv) | Chance Kremer, 2026. |
| 5 | 821 | No | Yes | `0.889419022146` | `0.889070822051` | `+3.482e-04` | 3144 | `delete_7_from_N828` | [code_5_821.csv](records/d5/code_5_821.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 5 | 822 | No | Yes | `0.889503300096` | `0.889070822051` | `+4.325e-04` | 3156 | `delete_6_from_N828` | [code_5_822.csv](records/d5/code_5_822.csv) | Chance Kremer, 2026. |
| 5 | 823 | No | Yes | `0.889559753895` | `0.889070822051` | `+4.889e-04` | 3168 | `delete_5_from_N828` | [code_5_823.csv](records/d5/code_5_823.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 5 | 824 | No | Yes | `0.889583667120` | `0.889070822051` | `+5.128e-04` | 3180 | `delete_4_from_N828` | [code_5_824.csv](records/d5/code_5_824.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 5 | 825 | No | Yes | `0.889589091135` | `0.889070822051` | `+5.183e-04` | 3192 | `delete_3_from_N828` | [code_5_825.csv](records/d5/code_5_825.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 5 | 826 | No | Yes | `0.889673751023` | `0.889070822051` | `+6.029e-04` | 3204 | `delete_2_from_N828` | [code_5_826.csv](records/d5/code_5_826.csv) | Chance Kremer, 2026. |
| 5 | 827 | No | Yes | `0.889847873196` | `0.889070822051` | `+7.771e-04` | 3216 | `delete_1_from_N828` | [code_5_827.csv](records/d5/code_5_827.csv) | Chance Kremer, 2026. |
| 5 | 828 | Yes | Yes | `0.889866000597` | `0.889070822051` | `+7.952e-04` | 3228 | `colab_hopf_m12` | [code_5_828.csv](records/d5/code_5_828.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 5 | 829 | No | Yes | `0.889973184257` | `0.889801166535` | `+1.720e-04` | 3151 | `delete_11_from_N840` | [code_5_829.csv](records/d5/code_5_829.csv) | Chance Kremer, 2026. |
| 5 | 830 | No | Yes | `0.890011926142` | `0.889801166535` | `+2.108e-04` | 3164 | `delete_10_from_N840` | [code_5_830.csv](records/d5/code_5_830.csv) | Chance Kremer, 2026. |
| 5 | 831 | No | Yes | `0.890026737567` | `0.889801166535` | `+2.256e-04` | 3177 | `delete_9_from_N840` | [code_5_831.csv](records/d5/code_5_831.csv) | Chance Kremer, 2026. |
| 5 | 832 | No | Yes | `0.890085421982` | `0.889801166535` | `+2.843e-04` | 3190 | `delete_8_from_N840` | [code_5_832.csv](records/d5/code_5_832.csv) | Chance Kremer, 2026. |
| 5 | 833 | No | Yes | `0.890174860243` | `0.889801166535` | `+3.737e-04` | 3203 | `delete_7_from_N840` | [code_5_833.csv](records/d5/code_5_833.csv) | Chance Kremer, 2026. |
| 5 | 834 | No | Yes | `0.890251653662` | `0.889801166535` | `+4.505e-04` | 3216 | `delete_6_from_N840` | [code_5_834.csv](records/d5/code_5_834.csv) | Chance Kremer, 2026. |
| 5 | 835 | No | Yes | `0.890295370648` | `0.889801166535` | `+4.942e-04` | 3230 | `delete_5_from_N840` | [code_5_835.csv](records/d5/code_5_835.csv) | Chance Kremer, 2026. |
| 5 | 836 | No | Yes | `0.890326455133` | `0.889801166535` | `+5.253e-04` | 3244 | `delete_4_from_N840` | [code_5_836.csv](records/d5/code_5_836.csv) | Chance Kremer, 2026. |
| 5 | 837 | No | Yes | `0.890433653452` | `0.889801166535` | `+6.325e-04` | 3258 | `delete_3_from_N840` | [code_5_837.csv](records/d5/code_5_837.csv) | Chance Kremer, 2026. |
| 5 | 838 | No | Yes | `0.890488048681` | `0.889801166535` | `+6.869e-04` | 3272 | `delete_2_from_N840` | [code_5_838.csv](records/d5/code_5_838.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 5 | 839 | No | Yes | `0.890666739728` | `0.889801166535` | `+8.656e-04` | 3286 | `delete_1_from_N840` | [code_5_839.csv](records/d5/code_5_839.csv) | Chance Kremer, 2026. |
| 5 | 840 | Yes | Yes | `0.890686971132` | `0.889801166535` | `+8.858e-04` | 3300 | `colab_hopf_m12` | [code_5_840.csv](records/d5/code_5_840.csv) | Chance Kremer, 2026. |
| 5 | 844 | No | Yes | `0.890872710281` | `0.890818411641` | `+5.430e-05` | 3234 | `delete_8_from_N852` | [code_5_844.csv](records/d5/code_5_844.csv) | Chance Kremer, 2026. |
| 5 | 845 | No | Yes | `0.891012727568` | `0.890818411641` | `+1.943e-04` | 3246 | `delete_7_from_N852` | [code_5_845.csv](records/d5/code_5_845.csv) | Chance Kremer, 2026. |
| 5 | 846 | No | Yes | `0.891060487523` | `0.890818411641` | `+2.421e-04` | 3258 | `delete_6_from_N852` | [code_5_846.csv](records/d5/code_5_846.csv) | Chance Kremer, 2026. |
| 5 | 847 | No | Yes | `0.891063185336` | `0.890818411641` | `+2.448e-04` | 3271 | `delete_5_from_N852` | [code_5_847.csv](records/d5/code_5_847.csv) | Chance Kremer, 2026. |
| 5 | 848 | No | Yes | `0.891094139260` | `0.890818411641` | `+2.757e-04` | 3284 | `delete_4_from_N852` | [code_5_848.csv](records/d5/code_5_848.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 5 | 849 | No | Yes | `0.891229054277` | `0.890818411641` | `+4.106e-04` | 3297 | `delete_3_from_N852` | [code_5_849.csv](records/d5/code_5_849.csv) | Chance Kremer, 2026. |
| 5 | 850 | No | Yes | `0.891371774349` | `0.890818411641` | `+5.534e-04` | 3310 | `delete_2_from_N852` | [code_5_850.csv](records/d5/code_5_850.csv) | Chance Kremer, 2026. |
| 5 | 851 | No | Yes | `0.891406689851` | `0.890818411641` | `+5.883e-04` | 3323 | `delete_1_from_N852` | [code_5_851.csv](records/d5/code_5_851.csv) | Chance Kremer, 2026. |
| 5 | 852 | Yes | Yes | `0.891477034205` | `0.890818411641` | `+6.586e-04` | 3336 | `colab_hopf_m12` | [code_5_852.csv](records/d5/code_5_852.csv) | Chance Kremer, 2026. |
| 5 | 854 | No | Yes | `0.891532562150` | `0.891493812775` | `+3.875e-05` | 3240 | `delete_10_from_N864` | [code_5_854.csv](records/d5/code_5_854.csv) | Chance Kremer, 2026. |
| 5 | 855 | No | Yes | `0.891624126202` | `0.891493812775` | `+1.303e-04` | 3252 | `delete_9_from_N864` | [code_5_855.csv](records/d5/code_5_855.csv) | Chance Kremer, 2026. |
| 5 | 856 | No | Yes | `0.891748755405` | `0.891493812775` | `+2.549e-04` | 3264 | `delete_8_from_N864` | [code_5_856.csv](records/d5/code_5_856.csv) | Chance Kremer, 2026. |
| 5 | 857 | No | Yes | `0.891823021814` | `0.891493812775` | `+3.292e-04` | 3276 | `delete_7_from_N864` | [code_5_857.csv](records/d5/code_5_857.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 5 | 858 | No | Yes | `0.891949617587` | `0.891493812775` | `+4.558e-04` | 3288 | `delete_6_from_N864` | [code_5_858.csv](records/d5/code_5_858.csv) | Chance Kremer, 2026. |
| 5 | 859 | No | Yes | `0.891958896651` | `0.891493812775` | `+4.651e-04` | 3300 | `delete_5_from_N864` | [code_5_859.csv](records/d5/code_5_859.csv) | Chance Kremer, 2026. |
| 5 | 860 | No | Yes | `0.891998747606` | `0.891493812775` | `+5.049e-04` | 3312 | `delete_4_from_N864` | [code_5_860.csv](records/d5/code_5_860.csv) | Chance Kremer, 2026. |
| 5 | 861 | No | Yes | `0.892060730638` | `0.891493812775` | `+5.669e-04` | 3324 | `delete_3_from_N864` | [code_5_861.csv](records/d5/code_5_861.csv) | Chance Kremer, 2026. |
| 5 | 862 | No | Yes | `0.892095235200` | `0.891493812775` | `+6.014e-04` | 3336 | `delete_2_from_N864` | [code_5_862.csv](records/d5/code_5_862.csv) | Chance Kremer, 2026. |
| 5 | 863 | No | Yes | `0.892110417580` | `0.891493812775` | `+6.166e-04` | 3348 | `delete_1_from_N864` | [code_5_863.csv](records/d5/code_5_863.csv) | Chance Kremer, 2026. |
| 5 | 864 | Yes | Yes | `0.892166337032` | `0.891493812775` | `+6.725e-04` | 3360 | `colab_hopf_m12` | [code_5_864.csv](records/d5/code_5_864.csv) | Chance Kremer, 2026. |
| 5 | 868 | No | Yes | `0.892453080045` | `0.892383964501` | `+6.912e-05` | 3348 | `delete_8_from_N876` | [code_5_868.csv](records/d5/code_5_868.csv) | Chance Kremer, 2026. |
| 5 | 869 | No | Yes | `0.892542256036` | `0.892383964501` | `+1.583e-04` | 3360 | `delete_7_from_N876` | [code_5_869.csv](records/d5/code_5_869.csv) | Chance Kremer, 2026. |
| 5 | 870 | No | Yes | `0.892572179959` | `0.892383964501` | `+1.882e-04` | 3372 | `delete_6_from_N876` | [code_5_870.csv](records/d5/code_5_870.csv) | Chance Kremer, 2026. |
| 5 | 871 | No | Yes | `0.892734339179` | `0.892383964501` | `+3.504e-04` | 3386 | `delete_5_from_N876` | [code_5_871.csv](records/d5/code_5_871.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 5 | 872 | No | Yes | `0.892764106199` | `0.892383964501` | `+3.801e-04` | 3400 | `delete_4_from_N876` | [code_5_872.csv](records/d5/code_5_872.csv) | Chance Kremer, 2026. |
| 5 | 873 | No | Yes | `0.892855403039` | `0.892383964501` | `+4.714e-04` | 3414 | `delete_3_from_N876` | [code_5_873.csv](records/d5/code_5_873.csv) | Chance Kremer, 2026. |
| 5 | 874 | No | Yes | `0.892885541653` | `0.892383964501` | `+5.016e-04` | 3428 | `delete_2_from_N876` | [code_5_874.csv](records/d5/code_5_874.csv) | Chance Kremer, 2026. |
| 5 | 875 | No | Yes | `0.892912752033` | `0.892383964501` | `+5.288e-04` | 3442 | `delete_1_from_N876` | [code_5_875.csv](records/d5/code_5_875.csv) | Chance Kremer, 2026. |
| 5 | 876 | Yes | Yes | `0.893030253468` | `0.892383964501` | `+6.463e-04` | 3456 | `colab_hopf_m12` | [code_5_876.csv](records/d5/code_5_876.csv) | Chance Kremer, 2026. |
| 5 | 883 | No | Yes | `0.893408145161` | `0.893383861204` | `+2.428e-05` | 3441 | `delete_5_from_N888` | [code_5_883.csv](records/d5/code_5_883.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 5 | 884 | No | Yes | `0.893434162565` | `0.893383861204` | `+5.030e-05` | 3456 | `delete_4_from_N888` | [code_5_884.csv](records/d5/code_5_884.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 5 | 885 | No | Yes | `0.893486067977` | `0.893383861204` | `+1.022e-04` | 3471 | `delete_3_from_N888` | [code_5_885.csv](records/d5/code_5_885.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 5 | 886 | No | Yes | `0.893597388967` | `0.893383861204` | `+2.135e-04` | 3486 | `delete_2_from_N888` | [code_5_886.csv](records/d5/code_5_886.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 5 | 887 | No | Yes | `0.893641393138` | `0.893383861204` | `+2.575e-04` | 3501 | `delete_1_from_N888` | [code_5_887.csv](records/d5/code_5_887.csv) | Chance Kremer, 2026. |
| 5 | 888 | Yes | Yes | `0.893735913600` | `0.893383861204` | `+3.521e-04` | 3516 | `colab_hopf_m12` | [code_5_888.csv](records/d5/code_5_888.csv) | Chance Kremer, 2026. |
| 5 | 894 | No | Yes | `0.894176243486` | `0.894172913356` | `+3.330e-06` | 3468 | `delete_6_from_N900` | [code_5_894.csv](records/d5/code_5_894.csv) | Chance Kremer, 2026. |
| 5 | 895 | No | Yes | `0.894282887520` | `0.894172913356` | `+1.100e-04` | 3480 | `delete_5_from_N900` | [code_5_895.csv](records/d5/code_5_895.csv) | Chance Kremer, 2026. |
| 5 | 896 | No | Yes | `0.894289080690` | `0.894172913356` | `+1.162e-04` | 3492 | `delete_4_from_N900` | [code_5_896.csv](records/d5/code_5_896.csv) | Chance Kremer, 2026. |
| 5 | 897 | No | Yes | `0.894329531104` | `0.894172913356` | `+1.566e-04` | 3504 | `delete_3_from_N900` | [code_5_897.csv](records/d5/code_5_897.csv) | Chance Kremer, 2026. |
| 5 | 898 | No | Yes | `0.894363102277` | `0.894172913356` | `+1.902e-04` | 3516 | `delete_2_from_N900` | [code_5_898.csv](records/d5/code_5_898.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 5 | 899 | No | Yes | `0.894476885988` | `0.894172913356` | `+3.040e-04` | 3528 | `delete_1_from_N900` | [code_5_899.csv](records/d5/code_5_899.csv) | Chance Kremer, 2026. |
| 5 | 900 | Yes | Yes | `0.894536901853` | `0.894172913356` | `+3.640e-04` | 3540 | `colab_hopf_m12` | [code_5_900.csv](records/d5/code_5_900.csv) | Chance Kremer, 2026. |
| 5 | 909 | No | Yes | `0.895001234738` | `0.894924307211` | `+7.693e-05` | 3598 | `delete_1_from_N910` | [code_5_909.csv](records/d5/code_5_909.csv) | Chance Kremer, 2026. |
| 5 | 910 | Yes | Yes | `0.895052793860` | `0.894924307211` | `+1.285e-04` | 3609 | `delete_1_from_N911` | [code_5_910.csv](records/d5/code_5_910.csv) | Chance Kremer, 2026. |
| 5 | 911 | Yes | Yes | `0.895095006286` | `0.894924307212` | `+1.707e-04` | 3614 | `delete_1_from_N912` | [code_5_911.csv](records/d5/code_5_911.csv) | Chance Kremer, 2026. |
| 5 | 912 | Yes | Yes | `0.895225461843` | `0.894924307220` | `+3.012e-04` | 3623 | `colab_hopf_m12+final_polish` | [code_5_912.csv](records/d5/code_5_912.csv) | Chance Kremer, 2026. |
| 5 | 936 | Yes | Yes | `0.896480014148` | `0.896462102041` | `+1.791e-05` | 3685 | `colab_hopf_m12+final_polish` | [code_5_936.csv](records/d5/code_5_936.csv) | Chance Kremer, 2026. |
| 5 | 1018 | No | Yes | `0.901066671579` | `0.901037124381` | `+2.955e-05` | 3998 | `delete_4_from_N1022` | [code_5_1018.csv](records/d5/code_5_1018.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 5 | 1019 | No | Yes | `0.901102450475` | `0.901037124381` | `+6.533e-05` | 4010 | `delete_3_from_N1022` | [code_5_1019.csv](records/d5/code_5_1019.csv) | Chance Kremer, 2026. |
| 5 | 1020 | No | Yes | `0.901181352292` | `0.901037124381` | `+1.442e-04` | 4022 | `delete_2_from_N1022` | [code_5_1020.csv](records/d5/code_5_1020.csv) | Chance Kremer, 2026. |
| 5 | 1021 | No | Yes | `0.901199177074` | `0.901037124381` | `+1.621e-04` | 4034 | `delete_1_from_N1022` | [code_5_1021.csv](records/d5/code_5_1021.csv) | Chance Kremer, 2026. |
| 5 | 1022 | Yes | Yes | `0.901288757991` | `0.901037124381` | `+2.516e-04` | 4046 | `colab_hopf_m14` | [code_5_1022.csv](records/d5/code_5_1022.csv) | Chance Kremer, 2026. |
| 6 | 422 | No | Yes | `0.766149343516` | `0.766044443118` | `+1.049e-04` | 421 | `delete_1_from_N423` | [code_6_422.csv](records/d6/code_6_422.csv) | Chance Kremer, 2026. |
| 6 | 423 | Yes | Yes | `0.766251604161` | `0.766044443118` | `+2.072e-04` | 423 | `gpu_hopf_m9+twist_m9+final_polish` | [code_6_423.csv](records/d6/code_6_423.csv) | Chance Kremer, 2026. |
| 6 | 424 | No | Yes | `0.766562050545` | `0.766556698552` | `+5.352e-06` | 1969 | `delete_8_from_N432` | [code_6_424.csv](records/d6/code_6_424.csv) | Chance Kremer, 2026. |
| 6 | 425 | No | Yes | `0.766684826645` | `0.766556698552` | `+1.281e-04` | 1981 | `delete_7_from_N432` | [code_6_425.csv](records/d6/code_6_425.csv) | Chance Kremer, 2026. |
| 6 | 426 | No | Yes | `0.766995423436` | `0.766556698552` | `+4.387e-04` | 1994 | `delete_6_from_N432` | [code_6_426.csv](records/d6/code_6_426.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 6 | 427 | No | Yes | `0.767257060376` | `0.766556698552` | `+7.004e-04` | 2008 | `delete_5_from_N432` | [code_6_427.csv](records/d6/code_6_427.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 6 | 428 | No | Yes | `0.767573487472` | `0.766556698552` | `+1.017e-03` | 2022 | `delete_4_from_N432` | [code_6_428.csv](records/d6/code_6_428.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 6 | 429 | No | Yes | `0.767898535463` | `0.766556698552` | `+1.342e-03` | 2036 | `delete_3_from_N432` | [code_6_429.csv](records/d6/code_6_429.csv) | Chance Kremer, 2026. |
| 6 | 430 | No | Yes | `0.768132975298` | `0.766556698552` | `+1.576e-03` | 2049 | `delete_2_from_N432` | [code_6_430.csv](records/d6/code_6_430.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 6 | 431 | No | Yes | `0.768237842626` | `0.766556698552` | `+1.681e-03` | 2063 | `delete_1_from_N432` | [code_6_431.csv](records/d6/code_6_431.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 6 | 432 | Yes | Yes | `0.768310603216` | `0.766556698552` | `+1.754e-03` | 2077 | `gpu_hopf_m9+final_polish` | [code_6_432.csv](records/d6/code_6_432.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 6 | 688 | Yes | Yes | `0.807419645471` | `0.807331392849` | `+8.825e-05` | 66 | `gpu_hcasc_hopf_m5_f690` | [code_6_688.csv](records/d6/code_6_688.csv) | Chance Kremer, 2026. |
| 6 | 689 | Yes | Yes | `0.807428974723` | `0.807331393156` | `+9.758e-05` | 55 | `delete_1_from_N690+final_polish` | [code_6_689.csv](records/d6/code_6_689.csv) | Chance Kremer, 2026. |
| 6 | 690 | Yes | Yes | `0.807468526840` | `0.807331393230` | `+1.371e-04` | 25 | `gpu_hopf_m5+final_polish` | [code_6_690.csv](records/d6/code_6_690.csv) | Chance Kremer, 2026. |
| 6 | 692 | No | Yes | `0.807713518518` | `0.807710415505` | `+3.103e-06` | 3390 | `delete_3_from_N695` | [code_6_692.csv](records/d6/code_6_692.csv) | Chance Kremer, 2026. |
| 6 | 693 | No | Yes | `0.807779251827` | `0.807710415505` | `+6.884e-05` | 3405 | `delete_2_from_N695` | [code_6_693.csv](records/d6/code_6_693.csv) | Chance Kremer, 2026. |
| 6 | 694 | No | Yes | `0.808044935494` | `0.807710415505` | `+3.345e-04` | 3420 | `delete_1_from_N695` | [code_6_694.csv](records/d6/code_6_694.csv) | Chance Kremer, 2026. |
| 6 | 695 | Yes | Yes | `0.808277817105` | `0.807710415505` | `+5.674e-04` | 3435 | `gpu_hopf_m5` | [code_6_695.csv](records/d6/code_6_695.csv) | Chance Kremer, 2026. |
| 6 | 696 | No | Yes | `0.808308843337` | `0.808040632768` | `+2.682e-04` | 3410 | `delete_4_from_N700` | [code_6_696.csv](records/d6/code_6_696.csv) | Chance Kremer, 2026. |
| 6 | 697 | No | Yes | `0.808588699310` | `0.808040632768` | `+5.481e-04` | 3425 | `delete_3_from_N700` | [code_6_697.csv](records/d6/code_6_697.csv) | Chance Kremer, 2026. |
| 6 | 698 | No | Yes | `0.808640469193` | `0.808040632768` | `+5.998e-04` | 3438 | `delete_2_from_N700` | [code_6_698.csv](records/d6/code_6_698.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 6 | 699 | No | Yes | `0.808657449873` | `0.808040632768` | `+6.168e-04` | 3451 | `delete_1_from_N700` | [code_6_699.csv](records/d6/code_6_699.csv) | Chance Kremer, 2026. |
| 6 | 700 | Yes | Yes | `0.808953759135` | `0.808040632768` | `+9.131e-04` | 3463 | `gpu_hopf_m5+final_polish` | [code_6_700.csv](records/d6/code_6_700.csv) | Chance Kremer, 2026. |
| 6 | 701 | No | Yes | `0.809184725366` | `0.808715239957` | `+4.695e-04` | 3362 | `delete_4_from_N705` | [code_6_701.csv](records/d6/code_6_701.csv) | Chance Kremer, 2026. |
| 6 | 702 | No | Yes | `0.809289906979` | `0.808715239957` | `+5.747e-04` | 3379 | `delete_3_from_N705` | [code_6_702.csv](records/d6/code_6_702.csv) | Chance Kremer, 2026. |
| 6 | 703 | No | Yes | `0.809599107030` | `0.808715239957` | `+8.839e-04` | 3396 | `delete_2_from_N705` | [code_6_703.csv](records/d6/code_6_703.csv) | Chance Kremer, 2026. |
| 6 | 704 | No | Yes | `0.809782480829` | `0.808715239957` | `+1.067e-03` | 3413 | `delete_1_from_N705` | [code_6_704.csv](records/d6/code_6_704.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 6 | 705 | Yes | Yes | `0.809815961722` | `0.808715239957` | `+1.101e-03` | 3430 | `gpu_hopf_m5` | [code_6_705.csv](records/d6/code_6_705.csv) | Chance Kremer, 2026. |
| 6 | 706 | Yes | Yes | `0.809840745932` | `0.808719033121` | `+1.122e-03` | 10 | `gpu_hcasc_hopf_m5_f710` | [code_6_706.csv](records/d6/code_6_706.csv) | Chance Kremer, 2026. |
| 6 | 707 | Yes | Yes | `0.810071035576` | `0.808719033136` | `+1.352e-03` | 11 | `delete_1_from_N708+final_polish` | [code_6_707.csv](records/d6/code_6_707.csv) | Chance Kremer, 2026. |
| 6 | 708 | Yes | Yes | `0.810545181013` | `0.808719033779` | `+1.826e-03` | 7 | `delete_1_from_N709` | [code_6_708.csv](records/d6/code_6_708.csv) | Chance Kremer, 2026. |
| 6 | 709 | Yes | Yes | `0.810562136892` | `0.808719034112` | `+1.843e-03` | 5 | `delete_1_from_N710` | [code_6_709.csv](records/d6/code_6_709.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 6 | 710 | Yes | Yes | `0.810592734130` | `0.808719034210` | `+1.874e-03` | 3 | `gpu_hopf_m5+final_polish` | [code_6_710.csv](records/d6/code_6_710.csv) | Chance Kremer, 2026. |
| 6 | 711 | No | Yes | `0.810793586919` | `0.809016994359` | `+1.777e-03` | 702 | `delete_9_from_N720` | [code_6_711.csv](records/d6/code_6_711.csv) | Chance Kremer, 2026. |
| 6 | 712 | No | Yes | `0.810939787525` | `0.809016994359` | `+1.923e-03` | 704 | `delete_8_from_N720` | [code_6_712.csv](records/d6/code_6_712.csv) | Chance Kremer, 2026. |
| 6 | 713 | No | Yes | `0.811187717834` | `0.809016994359` | `+2.171e-03` | 706 | `delete_7_from_N720` | [code_6_713.csv](records/d6/code_6_713.csv) | Chance Kremer, 2026. |
| 6 | 714 | No | Yes | `0.811336361898` | `0.809016994359` | `+2.319e-03` | 708 | `delete_6_from_N720` | [code_6_714.csv](records/d6/code_6_714.csv) | Chance Kremer, 2026. |
| 6 | 715 | No | Yes | `0.811459958400` | `0.809016994359` | `+2.443e-03` | 710 | `delete_5_from_N720` | [code_6_715.csv](records/d6/code_6_715.csv) | Chance Kremer, 2026. |
| 6 | 716 | No | Yes | `0.811702337809` | `0.809016994359` | `+2.685e-03` | 712 | `delete_4_from_N720` | [code_6_716.csv](records/d6/code_6_716.csv) | Chance Kremer, 2026. |
| 6 | 717 | No | Yes | `0.811820256825` | `0.809016994359` | `+2.803e-03` | 714 | `delete_3_from_N720` | [code_6_717.csv](records/d6/code_6_717.csv) | Chance Kremer, 2026. |
| 6 | 718 | No | Yes | `0.811924131245` | `0.809016994359` | `+2.907e-03` | 716 | `delete_2_from_N720` | [code_6_718.csv](records/d6/code_6_718.csv) | Chance Kremer, 2026. |
| 6 | 719 | No | Yes | `0.812089157264` | `0.809016994359` | `+3.072e-03` | 718 | `delete_1_from_N720` | [code_6_719.csv](records/d6/code_6_719.csv) | Chance Kremer, 2026. |
| 6 | 720 | Yes | Yes | `0.812247240644` | `0.809016994359` | `+3.230e-03` | 720 | `gpu_hopf_m10+twist_m10+final_polish` | [code_6_720.csv](records/d6/code_6_720.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 6 | 721 | Yes | Yes | `0.812406745471` | `0.810654760775` | `+1.752e-03` | 3474 | `gpu_hcasc_hopf_m10_f730` | [code_6_721.csv](records/d6/code_6_721.csv) | Chance Kremer, 2026. |
| 6 | 722 | Yes | Yes | `0.812460639972` | `0.810654760781` | `+1.806e-03` | 3481 | `delete_2_from_N724` | [code_6_722.csv](records/d6/code_6_722.csv) | Chance Kremer, 2026. |
| 6 | 723 | No | Yes | `0.812604099731` | `0.810654760782` | `+1.949e-03` | 3492 | `delete_1_from_N724` | [code_6_723.csv](records/d6/code_6_723.csv) | Chance Kremer, 2026. |
| 6 | 724 | Yes | Yes | `0.812850550996` | `0.810654760782` | `+2.196e-03` | 3503 | `delete_1_from_N725+final_polish` | [code_6_724.csv](records/d6/code_6_724.csv) | Chance Kremer, 2026. |
| 6 | 725 | Yes | Yes | `0.812921975992` | `0.810654760785` | `+2.267e-03` | 3516 | `delete_1_from_N726` | [code_6_725.csv](records/d6/code_6_725.csv) | Chance Kremer, 2026. |
| 6 | 726 | Yes | Yes | `0.813032449440` | `0.810654760788` | `+2.378e-03` | 3523 | `delete_1_from_N727` | [code_6_726.csv](records/d6/code_6_726.csv) | Chance Kremer, 2026. |
| 6 | 727 | Yes | Yes | `0.813171097363` | `0.810654760789` | `+2.516e-03` | 3532 | `delete_1_from_N728+final_polish` | [code_6_727.csv](records/d6/code_6_727.csv) | Chance Kremer, 2026. |
| 6 | 728 | Yes | Yes | `0.813467500836` | `0.810654760794` | `+2.813e-03` | 3535 | `gpu_hcasc_hopf_m10_f730` | [code_6_728.csv](records/d6/code_6_728.csv) | Chance Kremer, 2026. |
| 6 | 729 | Yes | Yes | `0.813500423201` | `0.810654760796` | `+2.846e-03` | 3543 | `delete_1_from_N730+final_polish` | [code_6_729.csv](records/d6/code_6_729.csv) | Chance Kremer, 2026. |
| 6 | 730 | Yes | Yes | `0.813703613412` | `0.810654760804` | `+3.049e-03` | 3546 | `gpu_hopf_m10+final_polish` | [code_6_730.csv](records/d6/code_6_730.csv) | Chance Kremer, 2026. |
| 6 | 731 | No | Yes | `0.813718733909` | `0.812033517894` | `+1.685e-03` | 3539 | `delete_6_from_N737` | [code_6_731.csv](records/d6/code_6_731.csv) | Chance Kremer, 2026. |
| 6 | 732 | No | Yes | `0.813914386032` | `0.812033517894` | `+1.881e-03` | 3550 | `delete_5_from_N737` | [code_6_732.csv](records/d6/code_6_732.csv) | Chance Kremer, 2026. |
| 6 | 733 | No | Yes | `0.813959171646` | `0.812033517894` | `+1.926e-03` | 3558 | `delete_4_from_N737` | [code_6_733.csv](records/d6/code_6_733.csv) | Chance Kremer, 2026. |
| 6 | 734 | No | Yes | `0.814139800698` | `0.812033517894` | `+2.106e-03` | 3566 | `delete_3_from_N737` | [code_6_734.csv](records/d6/code_6_734.csv) | Chance Kremer, 2026. |
| 6 | 735 | No | Yes | `0.814243366734` | `0.812033517894` | `+2.210e-03` | 3574 | `delete_2_from_N737` | [code_6_735.csv](records/d6/code_6_735.csv) | Chance Kremer, 2026. |
| 6 | 736 | No | Yes | `0.814278760910` | `0.812033517894` | `+2.245e-03` | 3585 | `delete_1_from_N737` | [code_6_736.csv](records/d6/code_6_736.csv) | Chance Kremer, 2026. |
| 6 | 737 | Yes | Yes | `0.814483293712` | `0.812033517894` | `+2.450e-03` | 3597 | `delete_3_from_N740` | [code_6_737.csv](records/d6/code_6_737.csv) | Chance Kremer, 2026. |
| 6 | 738 | No | Yes | `0.814515370010` | `0.812033517895` | `+2.482e-03` | 3607 | `delete_2_from_N740` | [code_6_738.csv](records/d6/code_6_738.csv) | Chance Kremer, 2026. |
| 6 | 739 | No | Yes | `0.814695503681` | `0.812033517895` | `+2.662e-03` | 3620 | `delete_1_from_N740` | [code_6_739.csv](records/d6/code_6_739.csv) | Chance Kremer, 2026. |
| 6 | 740 | Yes | Yes | `0.814769112484` | `0.812033517895` | `+2.736e-03` | 3630 | `gpu_hopf_m10+final_polish` | [code_6_740.csv](records/d6/code_6_740.csv) | Chance Kremer, 2026. |
| 6 | 741 | No | Yes | `0.814891318481` | `0.812721141843` | `+2.170e-03` | 3573 | `delete_9_from_N750` | [code_6_741.csv](records/d6/code_6_741.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 6 | 742 | No | Yes | `0.814982299354` | `0.812721141843` | `+2.261e-03` | 3586 | `delete_8_from_N750` | [code_6_742.csv](records/d6/code_6_742.csv) | Chance Kremer, 2026. |
| 6 | 743 | No | Yes | `0.815165455939` | `0.812721141843` | `+2.444e-03` | 3599 | `delete_7_from_N750` | [code_6_743.csv](records/d6/code_6_743.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 6 | 744 | No | Yes | `0.815291040830` | `0.812721141843` | `+2.570e-03` | 3612 | `delete_6_from_N750` | [code_6_744.csv](records/d6/code_6_744.csv) | Chance Kremer, 2026. |
| 6 | 745 | No | Yes | `0.815415442644` | `0.812721141843` | `+2.694e-03` | 3625 | `delete_5_from_N750` | [code_6_745.csv](records/d6/code_6_745.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 6 | 746 | No | Yes | `0.815435200197` | `0.812721141843` | `+2.714e-03` | 3639 | `delete_4_from_N750` | [code_6_746.csv](records/d6/code_6_746.csv) | Chance Kremer, 2026. |
| 6 | 747 | No | Yes | `0.815694316948` | `0.812721141843` | `+2.973e-03` | 3653 | `delete_3_from_N750` | [code_6_747.csv](records/d6/code_6_747.csv) | Chance Kremer, 2026. |
| 6 | 748 | No | Yes | `0.815776204880` | `0.812721141843` | `+3.055e-03` | 3667 | `delete_2_from_N750` | [code_6_748.csv](records/d6/code_6_748.csv) | Chance Kremer, 2026. |
| 6 | 749 | No | Yes | `0.815905983764` | `0.812721141843` | `+3.185e-03` | 3681 | `delete_1_from_N750` | [code_6_749.csv](records/d6/code_6_749.csv) | Chance Kremer, 2026. |
| 6 | 750 | Yes | Yes | `0.816031160793` | `0.812721141843` | `+3.310e-03` | 3695 | `gpu_hopf_m5` | [code_6_750.csv](records/d6/code_6_750.csv) | Chance Kremer, 2026. |
| 6 | 751 | No | Yes | `0.816219717598` | `0.814525182425` | `+1.695e-03` | 3585 | `delete_9_from_N760` | [code_6_751.csv](records/d6/code_6_751.csv) | Chance Kremer, 2026. |
| 6 | 752 | No | Yes | `0.816255144430` | `0.814525182425` | `+1.730e-03` | 3600 | `delete_8_from_N760` | [code_6_752.csv](records/d6/code_6_752.csv) | Chance Kremer, 2026. |
| 6 | 753 | No | Yes | `0.816382372694` | `0.814525182425` | `+1.857e-03` | 3615 | `delete_7_from_N760` | [code_6_753.csv](records/d6/code_6_753.csv) | Chance Kremer, 2026. |
| 6 | 754 | No | Yes | `0.816508638966` | `0.814525182425` | `+1.983e-03` | 3630 | `delete_6_from_N760` | [code_6_754.csv](records/d6/code_6_754.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 6 | 755 | No | Yes | `0.816639927317` | `0.814525182425` | `+2.115e-03` | 3645 | `delete_5_from_N760` | [code_6_755.csv](records/d6/code_6_755.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 6 | 756 | No | Yes | `0.816681495611` | `0.814525182425` | `+2.156e-03` | 3660 | `delete_4_from_N760` | [code_6_756.csv](records/d6/code_6_756.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 6 | 757 | No | Yes | `0.816828523160` | `0.814525182425` | `+2.303e-03` | 3675 | `delete_3_from_N760` | [code_6_757.csv](records/d6/code_6_757.csv) | Chance Kremer, 2026. |
| 6 | 758 | No | Yes | `0.816890875991` | `0.814525182425` | `+2.366e-03` | 3690 | `delete_2_from_N760` | [code_6_758.csv](records/d6/code_6_758.csv) | Chance Kremer, 2026. |
| 6 | 759 | No | Yes | `0.817103010705` | `0.814525182425` | `+2.578e-03` | 3705 | `delete_1_from_N760` | [code_6_759.csv](records/d6/code_6_759.csv) | Chance Kremer, 2026. |
| 6 | 760 | Yes | Yes | `0.817161786815` | `0.814525182425` | `+2.637e-03` | 3720 | `gpu_hopf_m10` | [code_6_760.csv](records/d6/code_6_760.csv) | Chance Kremer, 2026. |
| 6 | 761 | Yes | Yes | `0.817191826508` | `0.816091624491` | `+1.100e-03` | 3652 | `delete_1_from_N762` | [code_6_761.csv](records/d6/code_6_761.csv) | Chance Kremer, 2026. |
| 6 | 762 | Yes | Yes | `0.817419985096` | `0.816091624492` | `+1.328e-03` | 3664 | `delete_1_from_N763` | [code_6_762.csv](records/d6/code_6_762.csv) | Chance Kremer, 2026. |
| 6 | 763 | Yes | Yes | `0.817547403916` | `0.816091624493` | `+1.456e-03` | 3673 | `delete_2_from_N765` | [code_6_763.csv](records/d6/code_6_763.csv) | Chance Kremer, 2026, doi:10.5281/zenodo.25018944. |
| 6 | 764 | No | Yes | `0.817634509157` | `0.816091624496` | `+1.543e-03` | 3684 | `delete_1_from_N765` | [code_6_764.csv](records/d6/code_6_764.csv) | Chance Kremer, 2026. |
| 6 | 765 | Yes | Yes | `0.817756057069` | `0.816091624496` | `+1.664e-03` | 3692 | `delete_2_from_N767` | [code_6_765.csv](records/d6/code_6_765.csv) | Chance Kremer, 2026. |
| 6 | 766 | No | Yes | `0.817838630100` | `0.816091624498` | `+1.747e-03` | 3699 | `delete_1_from_N767` | [code_6_766.csv](records/d6/code_6_766.csv) | Chance Kremer, 2026. |
| 6 | 767 | Yes | Yes | `0.817958291300` | `0.816091624498` | `+1.867e-03` | 3709 | `delete_1_from_N768` | [code_6_767.csv](records/d6/code_6_767.csv) | Chance Kremer, 2026, doi:10.5281/zenodo.25018944. |
| 6 | 768 | Yes | Yes | `0.818023733283` | `0.816091624501` | `+1.932e-03` | 3720 | `delete_1_from_N769` | [code_6_768.csv](records/d6/code_6_768.csv) | Chance Kremer, 2026. |
| 6 | 769 | Yes | Yes | `0.818067821658` | `0.816091624504` | `+1.976e-03` | 3730 | `delete_1_from_N770` | [code_6_769.csv](records/d6/code_6_769.csv) | Chance Kremer, 2026. |
| 6 | 770 | Yes | Yes | `0.818115817451` | `0.816091624529` | `+2.024e-03` | 3737 | `gpu_hopf_m10+final_polish` | [code_6_770.csv](records/d6/code_6_770.csv) | Chance Kremer, 2026. |
| 6 | 771 | Yes | Yes | `0.818268947092` | `0.817208594453` | `+1.060e-03` | 1 | `delete_2_from_N773+final_polish` | [code_6_771.csv](records/d6/code_6_771.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 6 | 772 | No | Yes | `0.818302626615` | `0.817209124071` | `+1.094e-03` | 3737 | `delete_1_from_N773` | [code_6_772.csv](records/d6/code_6_772.csv) | Chance Kremer, 2026. |
| 6 | 773 | Yes | Yes | `0.818505804650` | `0.817209124071` | `+1.297e-03` | 3746 | `delete_1_from_N774` | [code_6_773.csv](records/d6/code_6_773.csv) | Chance Kremer, 2026. |
| 6 | 774 | Yes | Yes | `0.818619870954` | `0.817209124075` | `+1.411e-03` | 3758 | `delete_4_from_N778` | [code_6_774.csv](records/d6/code_6_774.csv) | Chance Kremer, 2026. |
| 6 | 775 | No | Yes | `0.818696169911` | `0.817209124079` | `+1.487e-03` | 3770 | `delete_3_from_N778` | [code_6_775.csv](records/d6/code_6_775.csv) | Chance Kremer, 2026. |
| 6 | 776 | No | Yes | `0.818778696214` | `0.817209124079` | `+1.570e-03` | 3778 | `delete_2_from_N778` | [code_6_776.csv](records/d6/code_6_776.csv) | Chance Kremer, 2026. |
| 6 | 777 | No | Yes | `0.818975977129` | `0.817209124079` | `+1.767e-03` | 3791 | `delete_1_from_N778` | [code_6_777.csv](records/d6/code_6_777.csv) | Chance Kremer, 2026. |
| 6 | 778 | Yes | Yes | `0.819021850698` | `0.817209124079` | `+1.813e-03` | 3802 | `delete_1_from_N779` | [code_6_778.csv](records/d6/code_6_778.csv) | Chance Kremer, 2026. |
| 6 | 779 | Yes | Yes | `0.819137957606` | `0.817209124085` | `+1.929e-03` | 3811 | `delete_1_from_N780` | [code_6_779.csv](records/d6/code_6_779.csv) | Chance Kremer, 2026. |
| 6 | 780 | Yes | Yes | `0.819227971129` | `0.817209124125` | `+2.019e-03` | 3815 | `gpu_hopf_m10+final_polish` | [code_6_780.csv](records/d6/code_6_780.csv) | Chance Kremer, 2026. |
| 6 | 781 | No | Yes | `0.819312430005` | `0.818273986020` | `+1.038e-03` | 3744 | `delete_9_from_N790` | [code_6_781.csv](records/d6/code_6_781.csv) | Chance Kremer, 2026. |
| 6 | 782 | No | Yes | `0.819407029296` | `0.818273986020` | `+1.133e-03` | 3758 | `delete_8_from_N790` | [code_6_782.csv](records/d6/code_6_782.csv) | Chance Kremer, 2026. |
| 6 | 783 | No | Yes | `0.819502183235` | `0.818273986020` | `+1.228e-03` | 3772 | `delete_7_from_N790` | [code_6_783.csv](records/d6/code_6_783.csv) | Chance Kremer, 2026. |
| 6 | 784 | No | Yes | `0.819597615613` | `0.818273986020` | `+1.324e-03` | 3786 | `delete_6_from_N790` | [code_6_784.csv](records/d6/code_6_784.csv) | Chance Kremer, 2026. |
| 6 | 785 | No | Yes | `0.819610528514` | `0.818273986020` | `+1.337e-03` | 3800 | `delete_5_from_N790` | [code_6_785.csv](records/d6/code_6_785.csv) | Chance Kremer, 2026, doi:10.5281/zenodo.25018944. |
| 6 | 786 | No | Yes | `0.819643933804` | `0.818273986020` | `+1.370e-03` | 3814 | `delete_4_from_N790` | [code_6_786.csv](records/d6/code_6_786.csv) | Chance Kremer, 2026. |
| 6 | 787 | No | Yes | `0.819819374703` | `0.818273986020` | `+1.545e-03` | 3828 | `delete_3_from_N790` | [code_6_787.csv](records/d6/code_6_787.csv) | Chance Kremer, 2026. |
| 6 | 788 | No | Yes | `0.819987041283` | `0.818273986020` | `+1.713e-03` | 3842 | `delete_2_from_N790` | [code_6_788.csv](records/d6/code_6_788.csv) | Chance Kremer, 2026. |
| 6 | 789 | No | Yes | `0.820042342053` | `0.818273986020` | `+1.768e-03` | 3856 | `delete_1_from_N790` | [code_6_789.csv](records/d6/code_6_789.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 6 | 790 | Yes | Yes | `0.820097028934` | `0.818273986020` | `+1.823e-03` | 3870 | `gpu_hopf_m10` | [code_6_790.csv](records/d6/code_6_790.csv) | Chance Kremer, 2026. |
| 6 | 791 | No | Yes | `0.820199436048` | `0.819545297503` | `+6.541e-04` | 3785 | `delete_9_from_N800` | [code_6_791.csv](records/d6/code_6_791.csv) | Chance Kremer, 2026. |
| 6 | 792 | No | Yes | `0.820318498826` | `0.819545297503` | `+7.732e-04` | 3800 | `delete_8_from_N800` | [code_6_792.csv](records/d6/code_6_792.csv) | Chance Kremer, 2026. |
| 6 | 793 | No | Yes | `0.820350802704` | `0.819545297503` | `+8.055e-04` | 3815 | `delete_7_from_N800` | [code_6_793.csv](records/d6/code_6_793.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 6 | 794 | No | Yes | `0.820472036263` | `0.819545297503` | `+9.267e-04` | 3830 | `delete_6_from_N800` | [code_6_794.csv](records/d6/code_6_794.csv) | Ilmari Vahteristo, New spherical codes by tuning an annealing solver, preprint, 2026, arXiv:2610.19988. |
| 6 | 795 | No | Yes | `0.820619687878` | `0.819545297503` | `+1.074e-03` | 3845 | `delete_5_from_N800` | [code_6_795.csv](records/d6/code_6_795.csv) | Chance Kremer, 2026, doi:10.5281/zenodo.25018944. |
| 6 | 796 | No | Yes | `0.820673009988` | `0.819545297503` | `+1.128e-03` | 3860 | `delete_4_from_N800` | [code_6_796.csv](records/d6/code_6_796.csv) | Chance Kremer, 2026. |
| 6 | 797 | No | Yes | `0.820766986509` | `0.819545297503` | `+1.222e-03` | 3875 | `delete_3_from_N800` | [code_6_797.csv](records/d6/code_6_797.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 6 | 798 | No | Yes | `0.820799140609` | `0.819545297503` | `+1.254e-03` | 3890 | `delete_2_from_N800` | [code_6_798.csv](records/d6/code_6_798.csv) | Chance Kremer, 2026. |
| 6 | 799 | No | Yes | `0.820974233816` | `0.819545297503` | `+1.429e-03` | 3905 | `delete_1_from_N800` | [code_6_799.csv](records/d6/code_6_799.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 6 | 800 | Yes | Yes | `0.821061732799` | `0.819545297503` | `+1.516e-03` | 3920 | `gpu_hopf_m10` | [code_6_800.csv](records/d6/code_6_800.csv) | Chance Kremer, 2026. |
| 6 | 801 | No | Yes | `0.821182301183` | `0.820296220710` | `+8.861e-04` | 3835 | `delete_9_from_N810` | [code_6_801.csv](records/d6/code_6_801.csv) | Ilmari Vahteristo, New spherical codes by tuning an annealing solver, preprint, 2026, arXiv:2610.19988. |
| 6 | 802 | No | Yes | `0.821257992635` | `0.820296220710` | `+9.618e-04` | 3850 | `delete_8_from_N810` | [code_6_802.csv](records/d6/code_6_802.csv) | Chance Kremer, 2026. |
| 6 | 803 | No | Yes | `0.821342978404` | `0.820296220710` | `+1.047e-03` | 3865 | `delete_7_from_N810` | [code_6_803.csv](records/d6/code_6_803.csv) | Chance Kremer, 2026. |
| 6 | 804 | No | Yes | `0.821382548994` | `0.820296220710` | `+1.086e-03` | 3880 | `delete_6_from_N810` | [code_6_804.csv](records/d6/code_6_804.csv) | Chance Kremer, 2026. |
| 6 | 805 | No | Yes | `0.821409767496` | `0.820296220710` | `+1.114e-03` | 3895 | `delete_5_from_N810` | [code_6_805.csv](records/d6/code_6_805.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 6 | 806 | No | Yes | `0.821442005262` | `0.820296220710` | `+1.146e-03` | 3910 | `delete_4_from_N810` | [code_6_806.csv](records/d6/code_6_806.csv) | Chance Kremer, 2026. |
| 6 | 807 | No | Yes | `0.821652424879` | `0.820296220710` | `+1.356e-03` | 3925 | `delete_3_from_N810` | [code_6_807.csv](records/d6/code_6_807.csv) | Ilmari Vahteristo, New spherical codes by tuning an annealing solver, preprint, 2026, arXiv:2610.19988. |
| 6 | 808 | No | Yes | `0.821771352380` | `0.820296220710` | `+1.475e-03` | 3940 | `delete_2_from_N810` | [code_6_808.csv](records/d6/code_6_808.csv) | Chance Kremer, 2026. |
| 6 | 809 | No | Yes | `0.821914271321` | `0.820296220710` | `+1.618e-03` | 3955 | `delete_1_from_N810` | [code_6_809.csv](records/d6/code_6_809.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 6 | 810 | Yes | Yes | `0.821924303103` | `0.820296220710` | `+1.628e-03` | 3970 | `gpu_hopf_m10` | [code_6_810.csv](records/d6/code_6_810.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 6 | 811 | No | Yes | `0.822060374787` | `0.821701944233` | `+3.584e-04` | 3894 | `delete_9_from_N820` | [code_6_811.csv](records/d6/code_6_811.csv) | Chance Kremer, 2026. |
| 6 | 812 | No | Yes | `0.822144978550` | `0.821701944233` | `+4.430e-04` | 3908 | `delete_8_from_N820` | [code_6_812.csv](records/d6/code_6_812.csv) | Ilmari Vahteristo, New spherical codes by tuning an annealing solver, preprint, 2026, arXiv:2610.19988. |
| 6 | 813 | No | Yes | `0.822188585469` | `0.821701944233` | `+4.866e-04` | 3922 | `delete_7_from_N820` | [code_6_813.csv](records/d6/code_6_813.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 6 | 814 | No | Yes | `0.822290358766` | `0.821701944233` | `+5.884e-04` | 3936 | `delete_6_from_N820` | [code_6_814.csv](records/d6/code_6_814.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 6 | 815 | No | Yes | `0.822384825938` | `0.821701944233` | `+6.829e-04` | 3950 | `delete_5_from_N820` | [code_6_815.csv](records/d6/code_6_815.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 6 | 816 | No | Yes | `0.822434216075` | `0.821701944233` | `+7.323e-04` | 3964 | `delete_4_from_N820` | [code_6_816.csv](records/d6/code_6_816.csv) | Ilmari Vahteristo, New spherical codes by tuning an annealing solver, preprint, 2026, arXiv:2610.19988. |
| 6 | 817 | No | Yes | `0.822544183568` | `0.821701944233` | `+8.422e-04` | 3978 | `delete_3_from_N820` | [code_6_817.csv](records/d6/code_6_817.csv) | Chance Kremer, 2026. |
| 6 | 818 | No | Yes | `0.822687562212` | `0.821701944233` | `+9.856e-04` | 3992 | `delete_2_from_N820` | [code_6_818.csv](records/d6/code_6_818.csv) | Chance Kremer, 2026. |
| 6 | 819 | No | Yes | `0.822756057698` | `0.821701944233` | `+1.054e-03` | 4006 | `delete_1_from_N820` | [code_6_819.csv](records/d6/code_6_819.csv) | Chance Kremer, 2026. |
| 6 | 820 | Yes | Yes | `0.822831930791` | `0.821701944233` | `+1.130e-03` | 4020 | `gpu_hopf_m10` | [code_6_820.csv](records/d6/code_6_820.csv) | Chance Kremer, 2026. |
| 6 | 821 | No | Yes | `0.822898072063` | `0.822700011477` | `+1.981e-04` | 3935 | `delete_9_from_N830` | [code_6_821.csv](records/d6/code_6_821.csv) | Chance Kremer, 2026. |
| 6 | 822 | No | Yes | `0.823007275265` | `0.822700011477` | `+3.073e-04` | 3950 | `delete_8_from_N830` | [code_6_822.csv](records/d6/code_6_822.csv) | Chance Kremer, 2026. |
| 6 | 823 | No | Yes | `0.823042145216` | `0.822700011477` | `+3.421e-04` | 3965 | `delete_7_from_N830` | [code_6_823.csv](records/d6/code_6_823.csv) | Chance Kremer, 2026. |
| 6 | 824 | No | Yes | `0.823161426534` | `0.822700011477` | `+4.614e-04` | 3980 | `delete_6_from_N830` | [code_6_824.csv](records/d6/code_6_824.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 6 | 825 | No | Yes | `0.823245505086` | `0.822700011477` | `+5.455e-04` | 3995 | `delete_5_from_N830` | [code_6_825.csv](records/d6/code_6_825.csv) | Chance Kremer, 2026. |
| 6 | 826 | No | Yes | `0.823333661791` | `0.822700011477` | `+6.337e-04` | 4010 | `delete_4_from_N830` | [code_6_826.csv](records/d6/code_6_826.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 6 | 827 | No | Yes | `0.823440505481` | `0.822700011477` | `+7.405e-04` | 4025 | `delete_3_from_N830` | [code_6_827.csv](records/d6/code_6_827.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 6 | 828 | No | Yes | `0.823520438125` | `0.822700011477` | `+8.204e-04` | 4040 | `delete_2_from_N830` | [code_6_828.csv](records/d6/code_6_828.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 6 | 829 | No | Yes | `0.823587461657` | `0.822700011477` | `+8.875e-04` | 4055 | `delete_1_from_N830` | [code_6_829.csv](records/d6/code_6_829.csv) | Chance Kremer, 2026. |
| 6 | 830 | Yes | Yes | `0.823696986115` | `0.822700011477` | `+9.970e-04` | 4070 | `gpu_hopf_m10` | [code_6_830.csv](records/d6/code_6_830.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 6 | 831 | No | Yes | `0.823816747381` | `0.823778939771` | `+3.781e-05` | 3998 | `delete_1_from_N832` | [code_6_831.csv](records/d6/code_6_831.csv) | Chance Kremer, 2026. |
| 6 | 832 | Yes | Yes | `0.823872846643` | `0.823778939771` | `+9.391e-05` | 4004 | `delete_1_from_N833` | [code_6_832.csv](records/d6/code_6_832.csv) | Ilmari Vahteristo, New spherical codes by tuning an annealing solver, preprint, 2026, arXiv:2610.19988. |
| 6 | 833 | Yes | Yes | `0.823946876120` | `0.823778939772` | `+1.679e-04` | 4013 | `delete_2_from_N835` | [code_6_833.csv](records/d6/code_6_833.csv) | Chance Kremer, 2026. |
| 6 | 834 | No | Yes | `0.824051396869` | `0.823778939774` | `+2.725e-04` | 4022 | `delete_1_from_N835` | [code_6_834.csv](records/d6/code_6_834.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 6 | 835 | Yes | Yes | `0.824123865562` | `0.823778939774` | `+3.449e-04` | 4030 | `delete_1_from_N836` | [code_6_835.csv](records/d6/code_6_835.csv) | Chance Kremer, 2026. |
| 6 | 836 | Yes | Yes | `0.824233280177` | `0.823778939777` | `+4.543e-04` | 4043 | `delete_1_from_N837` | [code_6_836.csv](records/d6/code_6_836.csv) | Chance Kremer, 2026. |
| 6 | 837 | Yes | Yes | `0.824251966513` | `0.823778939779` | `+4.730e-04` | 4050 | `delete_1_from_N838` | [code_6_837.csv](records/d6/code_6_837.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 6 | 838 | Yes | Yes | `0.824362325668` | `0.823778939781` | `+5.834e-04` | 4059 | `delete_2_from_N840` | [code_6_838.csv](records/d6/code_6_838.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 6 | 839 | No | Yes | `0.824474937451` | `0.823778939806` | `+6.960e-04` | 4070 | `delete_1_from_N840` | [code_6_839.csv](records/d6/code_6_839.csv) | Chance Kremer, 2026. |
| 6 | 840 | Yes | Yes | `0.824502506960` | `0.823778939806` | `+7.236e-04` | 4080 | `gpu_hopf_m10+final_polish` | [code_6_840.csv](records/d6/code_6_840.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 6 | 842 | No | Yes | `0.824697215216` | `0.824688630266` | `+8.585e-06` | 4050 | `delete_8_from_N850` | [code_6_842.csv](records/d6/code_6_842.csv) | Chance Kremer, 2026. |
| 6 | 843 | No | Yes | `0.824830377480` | `0.824688630266` | `+1.417e-04` | 4065 | `delete_7_from_N850` | [code_6_843.csv](records/d6/code_6_843.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 6 | 844 | No | Yes | `0.824856594017` | `0.824688630266` | `+1.680e-04` | 4080 | `delete_6_from_N850` | [code_6_844.csv](records/d6/code_6_844.csv) | Chance Kremer, 2026. |
| 6 | 845 | No | Yes | `0.824936608349` | `0.824688630266` | `+2.480e-04` | 4095 | `delete_5_from_N850` | [code_6_845.csv](records/d6/code_6_845.csv) | Chance Kremer, 2026. |
| 6 | 846 | No | Yes | `0.825057104745` | `0.824688630266` | `+3.685e-04` | 4110 | `delete_4_from_N850` | [code_6_846.csv](records/d6/code_6_846.csv) | Chance Kremer, 2026. |
| 6 | 847 | No | Yes | `0.825085977177` | `0.824688630266` | `+3.973e-04` | 4125 | `delete_3_from_N850` | [code_6_847.csv](records/d6/code_6_847.csv) | Chance Kremer, 2026. |
| 6 | 848 | No | Yes | `0.825154224518` | `0.824688630266` | `+4.656e-04` | 4140 | `delete_2_from_N850` | [code_6_848.csv](records/d6/code_6_848.csv) | Chance Kremer, 2026. |
| 6 | 849 | No | Yes | `0.825253176047` | `0.824688630266` | `+5.645e-04` | 4155 | `delete_1_from_N850` | [code_6_849.csv](records/d6/code_6_849.csv) | Chance Kremer, 2026. |
| 6 | 850 | Yes | Yes | `0.825331437631` | `0.824688630266` | `+6.428e-04` | 4170 | `gpu_hopf_m10` | [code_6_850.csv](records/d6/code_6_850.csv) | Chance Kremer, 2026. |
| 6 | 855 | No | Yes | `0.825766733476` | `0.825744499263` | `+2.223e-05` | 4150 | `delete_5_from_N860` | [code_6_855.csv](records/d6/code_6_855.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 6 | 856 | No | Yes | `0.825832272123` | `0.825744499263` | `+8.777e-05` | 4164 | `delete_4_from_N860` | [code_6_856.csv](records/d6/code_6_856.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 6 | 857 | No | Yes | `0.825925839152` | `0.825744499263` | `+1.813e-04` | 4178 | `delete_3_from_N860` | [code_6_857.csv](records/d6/code_6_857.csv) | Chance Kremer, 2026. |
| 6 | 858 | No | Yes | `0.826013581305` | `0.825744499263` | `+2.691e-04` | 4192 | `delete_2_from_N860` | [code_6_858.csv](records/d6/code_6_858.csv) | Ilmari Vahteristo, New spherical codes by tuning an annealing solver, preprint, 2026, arXiv:2610.19988. |
| 6 | 859 | No | Yes | `0.826108649977` | `0.825744499263` | `+3.642e-04` | 4206 | `delete_1_from_N860` | [code_6_859.csv](records/d6/code_6_859.csv) | Chance Kremer, 2026. |
| 6 | 860 | Yes | Yes | `0.826213061837` | `0.825744499263` | `+4.686e-04` | 4220 | `gpu_hopf_m10+final_polish` | [code_6_860.csv](records/d6/code_6_860.csv) | Chance Kremer, 2026. |
| 6 | 865 | No | Yes | `0.826646731201` | `0.826545176498` | `+1.016e-04` | 4185 | `delete_5_from_N870` | [code_6_865.csv](records/d6/code_6_865.csv) | Chance Kremer, 2026. |
| 6 | 866 | No | Yes | `0.826660742540` | `0.826545176498` | `+1.156e-04` | 4200 | `delete_4_from_N870` | [code_6_866.csv](records/d6/code_6_866.csv) | Ilmari Vahteristo, New spherical codes by tuning an annealing solver, preprint, 2026, arXiv:2610.19988. |
| 6 | 867 | No | Yes | `0.826785855338` | `0.826545176498` | `+2.407e-04` | 4215 | `delete_3_from_N870` | [code_6_867.csv](records/d6/code_6_867.csv) | Chance Kremer, 2026. |
| 6 | 868 | No | Yes | `0.826854346377` | `0.826545176498` | `+3.092e-04` | 4230 | `delete_2_from_N870` | [code_6_868.csv](records/d6/code_6_868.csv) | Chance Kremer, 2026. |
| 6 | 869 | No | Yes | `0.826942137517` | `0.826545176498` | `+3.970e-04` | 4245 | `delete_1_from_N870` | [code_6_869.csv](records/d6/code_6_869.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 6 | 870 | Yes | Yes | `0.826962145202` | `0.826545176498` | `+4.170e-04` | 4260 | `gpu_hopf_m10` | [code_6_870.csv](records/d6/code_6_870.csv) | Chance Kremer, 2026. |
| 6 | 880 | Yes | Yes | `0.827842563451` | `0.827762178192` | `+8.039e-05` | 4320 | `gpu_hopf_m10` | [code_6_880.csv](records/d6/code_6_880.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 6 | 888 | No | Yes | `0.828413048301` | `0.828389981746` | `+2.307e-05` | 4340 | `delete_2_from_N890` | [code_6_888.csv](records/d6/code_6_888.csv) | Chance Kremer, 2026. |
| 6 | 889 | No | Yes | `0.828474418598` | `0.828389981746` | `+8.444e-05` | 4355 | `delete_1_from_N890` | [code_6_889.csv](records/d6/code_6_889.csv) | Vadim Borisov, 2026, https://numaro.tech/research/spherical-codes/. |
| 6 | 890 | Yes | Yes | `0.828561336511` | `0.828389981746` | `+1.714e-04` | 4370 | `gpu_hopf_m10` | [code_6_890.csv](records/d6/code_6_890.csv) | Chance Kremer, 2026. |
