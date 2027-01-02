# Population Geometry v134 | VM measurements

The primary display uses the native mesh, order 32 and a target of 2e−14. Each shift verdict includes both width meshes.
The two comparison thresholds are 5e−14 and 2e−14. The 2e−15 pass is a stress test. See README for the sign rules and the separate edge and dip checks.

## Across nine settings per bridge

|Source|Above|Below|Mixed|Unresolved|Shift|Dips removed|Dips persistent|
|---|---:|---:|---:|---:|---|---:|---:|
|14977|9|0|0|0|above|0|0|
|14979|9|0|0|0|above|0|0|
|16001|0|0|4|5|unresolved|9|0|

Dip counts apply only to 16001. A sampled dip persisting on both meshes would still need an independent geometry check.

## Achieved stationarity

|Target|Crest solves|Stalls|Iteration caps|Largest residual|
|---|---:|---:|---:|---:|
|2e-13|12775680|0|0|1.9999973899231804e-13|
|5e-14|12698542|0|0|4.999993474807951e-14|
|2e-14|12656782|0|0|1.999962695453661e-14|
|2e-15|12032860|1150718|0|1.25507243486922e-14|

## Diagnostics by requested tolerance

|Target|Settings|Flagged|Single selected crossing at both orders|Positive direct slopes|Available slopes|
|---|---:|---:|---:|---:|---:|
|2e-13|54|29|54|248|324|
|5e-14|54|5|54|268|324|
|2e-14|54|0|54|272|324|
|2e-15|54|54|54|280|324|

## Peak-to-crossing ratio

|Source|Model|Panels|Side|Primary ρ|Low|High|Shift|Dip|Edge|Stress|
|---|---|---:|---|---:|---:|---:|---|---|---|---|
|16001|reference|1024|backward|0.4988648|0.498525247|0.502328374|unresolved|removed|negative|missed_target|
|16001|half_slope|1024|backward|0.498953097|0.498090784|0.502103173|unresolved|removed|negative|missed_target|
|16001|back|1024|backward|0.501432456|0.498951597|0.501713785|mixed|removed|negative|missed_target|
|14979|reference|1024|forward|0.500390685|0.500358569|0.500426694|above|not_tested|negative|missed_target|
|14979|half_slope|1024|forward|0.500373383|0.50034586|0.500400676|above|not_tested|negative|missed_target|
|14979|back|1024|forward|0.500366053|0.500328714|0.500371692|above|not_tested|negative|missed_target|
|14977|reference|1024|backward|0.500417554|0.500285677|0.500450188|above|not_tested|negative|missed_target|
|14977|half_slope|1024|backward|0.500401821|0.500221101|0.500451953|above|not_tested|negative|missed_target|
|14977|back|1024|backward|0.50038553|0.500325329|0.500455748|above|not_tested|negative|missed_target|
|16001|reference|2048|backward|0.500698682|0.497923905|0.501994421|unresolved|removed|negative|missed_target|
|16001|half_slope|2048|backward|0.49882222|0.496549483|0.501624299|mixed|removed|negative|missed_target|
|16001|back|2048|backward|0.499005172|0.497965957|0.50039304|mixed|removed|negative|missed_target|
|14979|reference|2048|forward|0.500383803|0.500340633|0.500399608|above|not_tested|negative|missed_target|
|14979|half_slope|2048|forward|0.500356708|0.500348433|0.500407046|above|not_tested|negative|missed_target|
|14979|back|2048|forward|0.500364367|0.500341233|0.500384625|above|not_tested|negative|missed_target|
|14977|reference|2048|backward|0.50035732|0.500244507|0.500434717|above|not_tested|negative|missed_target|
|14977|half_slope|2048|backward|0.50044888|0.5003265|0.500474345|above|not_tested|negative|missed_target|
|14977|back|2048|backward|0.500412579|0.500285711|0.500480145|above|not_tested|negative|missed_target|
|16001|reference|4096|backward|0.501472539|0.499189877|0.502286776|mixed|removed|negative|missed_target|
|16001|half_slope|4096|backward|0.50068143|0.498521265|0.503543966|unresolved|removed|negative|missed_target|
|16001|back|4096|backward|0.500582038|0.498636352|0.503445431|unresolved|removed|negative|missed_target|
|14979|reference|4096|forward|0.500380406|0.500329084|0.500400807|above|not_tested|negative|missed_target|
|14979|half_slope|4096|forward|0.500366358|0.500344719|0.500414967|above|not_tested|negative|missed_target|
|14979|back|4096|forward|0.50035071|0.500338574|0.500380423|above|not_tested|negative|missed_target|
|14977|reference|4096|backward|0.500345214|0.500289328|0.500404173|above|not_tested|negative|missed_target|
|14977|half_slope|4096|backward|0.500379875|0.500283364|0.500413391|above|not_tested|negative|missed_target|
|14977|back|4096|backward|0.500362807|0.500294999|0.500439783|above|not_tested|negative|missed_target|

Ranges describe the spread of available estimators. Read the verdict even if a partial range lies wholly above half. Missing or excluded settings remain in the detailed tables. Geometric transport at fixed drift alone cannot establish feedback or intrinsic time dynamics.
