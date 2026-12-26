# Population Geometry v119 — Signed Crest Continuation, Mirror-Shape Affinity & Frame-Covariant Dominance Discrimination Audit

VM measurements · PCHIP shape4

## Frame sensitivity at finest resolution

Positive balance favors the positive crest. Frame 0 is CF, frame 1 is EF. Review indicates a continuation warning.

|Bridge|Model|Alignment|Lowest balance|Highest balance|Verdict|
|---|---|---|---:|---:|---|
|14977 → 16513|reference|time|-0.4274358385212211|-0.3887649619596428|negative|
|14977 → 16513|reference|arc|-0.41776383938676437|-0.41757699234868945|review|
|14977 → 16513|half_slope|time|-0.4274308037058733|-0.38875967199056066|negative|
|14977 → 16513|half_slope|arc|-0.4177587512337288|-0.4175718631000476|review|
|14977 → 16513|back|time|-0.42818870189546543|-0.3894743676531006|negative|
|14977 → 16513|back|arc|-0.418488127373474|-0.4183079990565511|review|
|14979 → 16515|reference|time|-3.5704496387652495e-05|0.017585170388469375|sensitive|
|14979 → 16515|reference|arc|0.0007846670751563763|0.0015895530267491114|review|
|14979 → 16515|half_slope|time|-2.9921539554406603e-05|0.017591062009447066|sensitive|
|14979 → 16515|half_slope|arc|0.0007905454176130789|0.001595471984409308|review|
|14979 → 16515|back|time|-0.0013724151406618234|0.016310462740678124|sensitive|
|14979 → 16515|back|arc|-0.0005546730488966609|0.00015891866645055224|review|
|16001 → 17537|reference|time|-0.14754532200864318|-0.1295016472264549|negative|
|16001 → 17537|reference|arc|-0.14891206282814515|-0.14865008828002152|review|
|16001 → 17537|half_slope|time|-0.1475394902438623|-0.12949565837848698|negative|
|16001 → 17537|half_slope|arc|-0.14890618181421775|-0.1486441652814029|review|
|16001 → 17537|back|time|-0.14815259651422497|-0.13008729167253194|negative|
|16001 → 17537|back|arc|-0.1495165388464133|-0.14925449047413153|review|

## Mirror beats both direct and flat controls

Counts are correlated comparisons. Clipped widths are separated.

|Source|Mode|Clipped|Wins|Eligible|
|---|---|---|---:|---:|
|14977|arc|0|0|69|
|14977|time|0|0|27|
|14977|time|1|0|54|
|14979|arc|0|50|54|
|14979|time|0|0|27|
|14979|time|1|0|54|
|16001|arc|0|45|54|
|16001|time|0|0|27|
|16001|time|1|0|54|

## Reference to back interpolation on the target bridge

|Grid|Frame|Left|Right|Broken intervals|
|---|---|---|---|---|
|1024|0.5|0.84765625|0.84814453125|0|
|1024|1.0|0.58056640625|0.5810546875|0|
|1024|0.0|None|None|44|
|2048|0.5|0.8349609375|0.83544921875|0|
|2048|1.0|0.5830078125|0.58349609375|0|
|2048|0.0|None|None|44|
|4096|0.5|0.828125|0.82861328125|0|
|4096|1.0|0.58544921875|0.5859375|0|
|4096|0.0|None|None|44|

Frame flags · {'ok': 745, 'pos_not_largest': 173}
Maximum projection rotation residual · 2.7755575615628914e-17
This identity checks coordinates. Dominance can still change with frame. Brackets describe sampled sign changes along an artificial coefficient path.
