# Cluster log directories

Cluster batches in `build/data/new/` (older) and `build/data/`: the commit (Ganak SHA) and what was tested.
Options are relative to the base `--maxcache 5000 --arjunverb 2`; `--mode` is set per track.
Results and decisions: `EXPERIMENTS.md`. Oldest first; add a line at the end for each new batch.

## Older runs: `build/data/new/`

One line per batch (`-*` = all its configs): month, Ganak SHA, configs, then the options that
differ between configs (`-` = not given). No file count = the full 1600-instance mccomp2324 set.
`vs X` = the batch also ran solver X. Not listed: ~140 batches of 2024-03..06 tuning sweeps on
100-200-instance per-track samples (`out-ganak-6*`/`7*.pbs101-*`).

```
out-ganak-6318929.pbs101-*                 2024-03 6368237b 7 cfgs, 200 files mc23t1, vs ApproxMC,ExactMC,sharpTD, --sbva 0/200; --cscore 0/1;~
out-ganak-6328707.pbs101-*                 2024-03 0630ee75 8 cfgs, 200 files mc23t1, vs ExactMC, --vivif 0/1; --sbva 200/0; --decide 0/1/2/3;~
out-ganak-6828273.pbs101-*                 2024-04 c437c3bf 609 files, default opts
out-ganak-6896385.pbs101-*                 2024-04 3da845b8 9 cfgs, 200 files mc23t1, vs sharpTD, --buddy -/1; --buddymaxcls -/30/25/15/10/7/5~
out-ganak-6965806.pbs101-*                 2024-05 07ce3447 7 cfgs, 400 files mc22t1, vs ExactMC,sharpTD, --restart 0/1; --tditers -/500; --rs~
out-ganak-7015279.pbs101-*                 2024-05 8e679931 6 cfgs, 400 files mc22t1, vs gpmc, --restart 0/1; --breakid -/1/0; --rstfirst -/40~
out-ganak-7028560.pbs101-*                 2024-05 b5927add 9 cfgs, 400 files mc22t1, --restart 0/1; --rstfirst -/700000/160000/80000/40000; -~
out-ganak-7041485.pbs101-*                 2024-05 d30ec846 9 cfgs, 2262 files, vs ExactMC,sharpTD, --restart 0/1; --rstfirst -/500/1000/2000/~
out-ganak-7173534.pbs101-*                 2024-05 72f3956f 9 cfgs, 200 files mc23t3, vs ApproxMC, --arjunextendmaxconfl -/100/500/2000/4000; ~
out-ganak-7178163.pbs101-*                 2024-05 72f3956f 4 cfgs, 200 files mc23t3, vs d4,gpmc, --restart -/1; --rstreadjust -/0; --rstfirst~
out-ganak-7178422.pbs101-*                 2024-05 22d89501 4 cfgs, 200 files mc23t1, vs d4,gpmc, --restart -/1; --rstreadjust -/0; --rstfirst~
out-ganak-7433580.pbs101-*                 2024-06 - 200 files mc23t3, vs d4
out-ganak-7466346.pbs101-*                 2024-06 0c32bbf0/2215e0cf 3 cfgs, 200 files mc23t1, vs d4, same opts, different builds
out-ganak-7491797.pbs101-*                 2024-06 0edf3173 4 cfgs, 200 files mc23t2, vs d4,gpmc, --maxcache 18000/26000; --precise 1/0
out-ganak-7505064.pbs101-*                 2024-06 0edf3173 5 cfgs, 200 files mc23t4, vs d4,gpmc, --tdminw 0.05/-; --tdexpmult 0.3/-; --precis~
out-ganak-7511833.pbs101-*                 2024-06 0edf3173 4 cfgs, 200 files mc23t3, vs d4,gpmc, --tdminw -/0.05; --tdexpmult -/0.3
out-ganak-7511977.pbs101-*                 2024-06 - 200 files mc23t3, vs gpmc
out-ganak-7558933.pbs101-*                 2024-06 ae23440c 6 cfgs, 100 files mc24t1, vs d4,gpmc, --vivifevery -/40000; --tdminw -/25/8; --tdm~
out-ganak-7559160.pbs101-*                 2024-06 ae23440c 6 cfgs, 100 files mc24t3, vs d4,gpmc, --tdminw -/0.05/0.5; --tdexpmult -/0.3; --vi~
out-ganak-7559210.pbs101-*                 2024-06 ae23440c 5 cfgs, 100 files mc24t2, vs d4,gpmc, --precise -/0; --tdminw -/7; --tdmaxw -/50
out-ganak-7601777.pbs101-*                 2024-06 84a2deb3 8 cfgs, 100 files mc24t4, vs d4,gpmc, --precise -/0; --arjunoraclefindbins -/1; --~
out-ganak-7608400.pbs101-*                 2024-06 c73901ff 6 cfgs, 100 files mc24t1, vs sharpTD, --tdminw 6/8; --tdmaxw 60/70; --arjunoraclef~
out-ganak-7608600.pbs101-*                 2024-06 c73901ff 6 cfgs, 100 files mc24t2, vs sharpTD, --tdminw 4/-; --tdmaxw 40/-; --arjunoraclefi~
out-ganak-7608982.pbs101-*                 2024-06 - 2 cfgs, 100 files mc24t1, vs sharpTD
out-ganak-7669369.pbs101-*                 2024-06 474c613c 100 files mc24t1, default opts; "Graph"
out-ganak-7669419.pbs101-*                 2024-06 474c613c 100 files mc24t2, default opts; "Graph"
out-ganak-7670361.pbs101-*                 2024-06 474c613c 100 files mc24t3, default opts; "Graph"
out-ganak-7670422.pbs101-*                 2024-06 474c613c 100 files mc24t4, default opts; "Graph"
out-ganak-mc2024-unw-13877443-*            2024-11 f3eed4e7 5 cfgs, 258 files mc24t1, --satrst 0/1/-; --satpolarcache 0/1/-; --satvsids 0/1/-;~
out-ganak-mc2024-unw-13877518-*            2024-11 0dab7a65 6 cfgs, 360 files mc24t1, --arjunextend 0/-; --optindep 0/-; --satsolver 0/-; --ch~
out-ganak-mc2024-all-13882587-*            2024-11 d130ce64 8 cfgs, 264 files mc24t1, --rsttype 7/8; --rstreadjust 0/1; --vsadsadjust 64/32; -~
out-ganak-mc2324-13889246-*                2024-11 c90e7a8e 13 cfgs, --arjunextend 0/-; --optindep 0/-; --satsolver 0/-; --chronobt 0/-; --vsa~
out-ganak-mc2324-13890807-*                2024-11 06c99d19 2 cfgs, --chronobt 0/-
out-ganak-mc2324-13911802-*                2024-11 cee8e562 6 cfgs, 400 files mc24t1, --chronobt -/0; --satsolver -/0; --buddy -/1; --buddymax~
out-ganak-mc2324-13929441-*                2024-12 7a8ba118 default opts; "Maybe dirty actually helps"
out-ganak-mc2324-13930324-*                2024-12 be7567a0 default opts; "Removing dirty"
out-ganak-mc2324-13931851-*                2024-12 9464b201 default opts; "Const"
out-ganak-mc2324-13935870-*                2024-12 241fcd20 default opts; "Less print"
out-ganak-mc2324-13943683-*                2024-12 e0926570 default opts; "Double bumping is not a good idea"
out-ganak-mc2324-13944875-*                2024-12 241fcd20 default opts; "Less print"
out-ganak-mc2324-13945685-*                2024-12 7313e979 default opts; "Updating to hopefully fix issue"
out-ganak-mc2324-13946763-*                2024-12 d4cebdc3 default opts; "Fixing counting bin clauses, finally"
out-ganak-mc2324-13972052-*                2024-12 f58d852f default opts; "Tighter datastructure, use float instead of double, use vec<>"
out-ganak-mc2324-13973015-*                2024-12 4e1ae7d2 default opts; "Let's have double as activities again"
out-ganak-mc2324-13977963-*                2024-12 4e1ae7d2 11 cfgs, --arjunextend 0/-; --optindep 0/-; --satsolver 0/-; --chronobt 0/-
out-ganak-mc2324-13982113-*                2024-12 b74499b6 default opts; "Fixing up"
out-ganak-mc2324-13982787-*                2024-12 f329d492 default opts; "Update blocking literal"
out-ganak-mc2324-13994954-*                2024-12 f9c1ad2e 2 cfgs, --freqscorediv 12/50
out-ganak-mc2324-14063135-*                2025-01 d622244b 12 cfgs, --arjunextend -/0; --optindep -/0; --satsolver -/0; --chronobt -/0
out-others-14063896-*                      2025-01 - 2 cfgs, 800 files mc24t1, vs d4,gpmc
out-ganak-mc2324-14065222-*                2025-01 d622244b 6 cfgs, --satrst 0/1/-; --satpolarcache 0/1/-; --satvsids 0/1/-; --satsolver -/0
out-others-14064941-*                      2025-01 - 2 cfgs, 800 files mc23t1, vs d4,gpmc
out-others-14064944-*                      2025-01 - vs sharpTD
out-others-d4                              2025-01 - vs d4
out-others-gpmc                            2025-01 - vs gpmc
out-ganak-mc2324-14072353-*                2025-01 dc50a0b2 2 cfgs, --tdcontract 0/-; --optindep -/0; --satrst -/0; --satpolarcache -/0; --sat~
out-ganak-mc2324-14086287-*                2025-01 dc50a0b2 6 cfgs, --sbvasteps -/0; --arjunextend -/0; --optindep -/0; --satrst -/0; --satpol~
out-ganak-mc2324-14098333-*                2025-01 dc50a0b2 6 cfgs, --sbvasteps -/10/100/1000/100000/1000000
out-ganak-mc2324-14145161-*                2025-02 c0493b41 4 cfgs, --tdlimit -/160/200/120
out-ganak-mc2324-14164796-*                2025-02 aded0273 4 cfgs, --arjunsamplcutoff -/10; --arjuncmsmult -/2/4
out-ganak-mc2324-14165187-*                2025-02 7cbc1045 5 cfgs, --arjunsamplcutoff -/10; --arjuncmsmult -/2; --arjunextendmaxconfl -/6000;~
out-ganak-mc2324-14167470-*                2025-02 e246dcbb 4 cfgs, --arjunsamplcutoff -/10; --arjuncmsmult -/2/4
out-ganak-mc2324-14171543-*                2025-02 321b2ee9 4 cfgs, --arjunsamplcutoff -/10; --arjunoraclefindbins -/10; --arjuncmsmult -/2
out-ganak-mc2324-14195954-*                2025-02 11433e58 4 cfgs, --arjuncmsmult -/2; --arjunoraclefindbins -/10; --arjunbackwmaxc -/80000
out-ganak-gpmc-mei-14294765-*              2025-03 - 1934 files (mei circuits), vs gpmc
out-ganak-gpmc-mei-14295250-*              2025-03 66aef0d3 1934 files (mei circuits), default opts; "Fixing multiplication"
out-ganak-gpmc-mei-14295899-*              2025-03 09432184 1934 files (mei circuits), default opts; "Fixing printing"
out-ganak-gpmc-parity-14296246-*           2025-03 53a1fb90 3 cfgs, 478 files (parity), --mode 4/5; --prime -/2/3
out-ganak-gpmc-parity-14298930-*           2025-03 53a1fb90 478 files (parity), default opts; "More speed via static_cast"
out-ganak-mccomp2324-14299825-*            2025-03 90a94569 2 cfgs, --blocked 0/1
out-ganak-mccomp2324-14309534-*            2025-03 - 2 cfgs, --blocked 0/1
out-ganak-mccomp2324-14321462-*            2025-03 - default opts
out-ganak-mccomp2324-14362931-*            2025-04 - default opts
out-ganak-mccomp2324-14366334-*            2025-04 e301d06f default opts; "Take advantage of explore update"
out-ganak-mccomp2324-14391524-*            2025-04 3f47f1f2 3 cfgs, --analyzecand 5/20/50
out-ganak-mccomp2324-14513393-*            2025-05 a61bfb28 default opts; "Cleaner interface"
out-ganak-mccomp2324-14513746-*            2025-05 6ff4fc62 default opts; "Graph"
out-ganak-mccomp2324-14519572-*            2025-05 0db11932 2 cfgs, same opts, different builds
out-ganak-mccomp2324-14528572-*            2025-05 087a4bf0 2 cfgs, --analyzecand 20/-
out-ganak-mccomp2324-14538562-*            2025-05 640f3c2d 2 cfgs, --vivifevery 30000/-
out-ganak-mccomp2324-14549970-*            2025-05 24eaff7b 2 cfgs, --sbvasteps 10000/-
out-ganak-mccomp2324-14552736-*            2025-05 63a1af6d 2 cfgs, --resolvsub 1/-
out-ganak-mccomp2324-14558670-*            2025-05 157bd635 2 cfgs, --arjuniter1 4/-
out-ganak-mccomp2324-14575065-*            2025-05 9531f8ff 2 cfgs, --rdbkeepused 1/-
out-ganak-mccomp2324-14576195-*            2025-05 4b47cf70 2 cfgs, --tdsteps 200000/400000
out-ganak-mccomp2324-14621165-*            2025-06 fab999c4 2 cfgs, --tdexpmult -/1.05
out-ganak-mccomp2324-14621994-*            2025-06 21914f40 2 cfgs, --tdmaxw -/90
out-ganak-mccomp2324-14624577-*            2025-06 21914f40 2 cfgs, --cache 0/-; --tdexpmult -/1.8
out-ganak-mccomp2324-14624580-*            2025-06 21914f40 2 cfgs, --tdexpmult 3/2.5
out-ganak-mccomp2324-14637456-*            2025-06 21914f40 2 cfgs, --vivifevery 30000/120000
out-ganak-mccomp2324-14648650-*            2025-06 9afc662b 2 cfgs, --restart -/1
out-ganak-mccomp2324-14655977-*            2025-06 ea538de8 2 cfgs, --sbvasteps -/20
out-ganak-mccomp2324-14656347-*            2025-06 b834a152 2 cfgs, --arjuncmsmult -/4
out-ganak-mccomp2324-14661402-*            2025-06 7d976360 4 cfgs, --weakenlim 1000/4000/20000/40000
out-ganak-mccomp2324-14675861-*            2025-06 7d976360 4 cfgs, --appmct -/1800; --tdlookiters -/20; --tditers -/200000
out-ganak-mccomp2324-15010600-*            2025-08 ab524216 2 cfgs, --tdoptindep -/0
out-ganak-mccomp2324-3382-*                2025-08 ab524216 2 cfgs, --tdoptindep -/0
out-ganak-mccomp2324-21238-*               2025-08 4327a41e 3 cfgs, --prob -/0
out-ganak-mccomp2324-21349-*               2025-08 7d976360 default opts; "Explose weakening"
out-ganak-mccomp2324-21481-*               2025-08 7659d244/7bfebfcf 2 cfgs, --prob 0/-; --tdmaxdensity -/0.5; --tdmaxedgeratio -/60
out-ganak-mccomp2324-33393-*               2025-08 2678a256 2 cfgs, --tdmaxdensity -/0.5; --tdmaxedgeratio -/60
out-ganak-mccomp2324-35541-*               2025-08 d234b32b default opts; "More forgiving conversion"
out-ganak-mccomp2324-37704-*               2025-08 4ff3326c default opts
out-ganak-mccomp2324-41122-*               2025-08 146ad38f default opts
out-ganak-mccomp2324-41923-*               2025-08 3a2c1890 default opts
out-ganak-mccomp2324-43391-*               2025-08 3e22e859 default opts
out-ganak-mccomp2324-44137-*               2025-08 a1f76a96 default opts
out-ganak-mccomp2324-209249-*              2025-10 a7d66913 default opts; "Update to macos-15-intel runner (#60)"
out-ganak-mccomp2324-343419-*              2025-10 f5000003 4 cfgs, --hc 0/1; --hcmult -/1.5/1.2/2.0
out-ganak-mccomp2324-357608-*              2025-10 fd82cc26 default opts
out-ganak-mccomp2324-606467-*              2025-12 aa44bde3 2 cfgs, --hc 0/1
out-ganak-mccomp2324-983755-*              2026-02 ea0d6382 2 cfgs, --puuraautarky -/1
out-ganak-mccomp2324-984574-*              2026-02 ea0d6382 2 cfgs, --puuraautarky -/1
out-ganak-mccomp2324-1140000-*             2026-03 5a1e6069 2 cfgs, default opts
out-ganak-mccomp2324-1140184-*             2026-03 c21c919c 2 cfgs, --sbvasteps -/0
out-ganak-mccomp2324-1146702-*             2026-03 f9953706 7 cfgs, --arjunoraclemult 1.5/4/2/-; --sbvasteps -/30000/10000/5000/1000
out-ganak-mccomp2324-1152658-*             2026-03 bc2c5445 5 cfgs, --puuraautarky -/1; --arjunoraclemult -/0.7/1.5/1.2
out-ganak-mccomp2324-1193808-*             2026-03 255f3da5 5 cfgs, --puuraautarky -/1; --lru -/1; --cachetime -/0; --restart -/1; --maxcubesp~
out-ganak-mccomp2324-1229753-*             2026-03 515855aa 5 cfgs, --puuraautarky 1/0; --restart -/1; --maxcubesperrst -/100/10; --smallcubed~
out-ganak-mccomp2324-1231407-*             2026-03 67aa4720 2 cfgs, --vivifevery -/30000
out-ganak-mccomp2324-1247484-*             2026-03 3c10c6a6 2 cfgs, --shrink -/0
out-ganak-mccomp2324-1250247-*             2026-03 61923989/848b95dc 4 cfgs, --rdbemarate 0/-/1; --updatelbdcutoff -/1
out-ganak-mccomp2324-1256426-*             2026-03 d1e46959 default opts; "Less include"
out-ganak-mccomp2324-1261017-*             2026-04 42dc0a45 default opts; "Much cleaner printing"
out-ganak-mccomp2324-1279568-*             2026-04 8f9022b1 default opts; "Fixing build for static binary"
out-ganak-mccomp2324-1282412-*             2026-04 e9746c0c default opts; "No preproc data with flag"
out-ganak-mccomp2324-1286085-*             2026-04 0d4eb58a 4 cfgs, --puuraconfig 1/2/3/4
```

## `build/data/`, one line per config

```
out-ganak-mccomp2324-1281478-0         8f9022b1 CMS preprocessing stats: default
out-ganak-mccomp2324-1282000-0         8b98b180 new Puura order: default
out-ganak-mccomp2324-1286556-0         7f33ede7 Puura configs, --wlcanon: --puuraconfig 0
out-ganak-mccomp2324-1286556-1         7f33ede7 Puura configs, --wlcanon: --wlcanon 10 --puuraconfig 0
out-ganak-mccomp2324-1286556-2         7f33ede7 Puura configs, --wlcanon: --wlcanon 7 --puuraconfig 0
out-ganak-mccomp2324-1286556-3         7f33ede7 Puura configs, --wlcanon: --wlcanon 0 --puuraconfig 0
out-ganak-mccomp2324-1286556-4         7f33ede7 Puura configs, --wlcanon: --wlcanon 0 --puuraconfig 5
out-ganak-mccomp2324-1286556-5         7f33ede7 Puura configs, --wlcanon: --wlcanon 0 --puuraconfig 6
out-ganak-mccomp2324-1286556-6         7f33ede7 Puura configs, --wlcanon: --wlcanon 0 --puuraconfig 7
out-ganak-mccomp2324-1286556-7         7f33ede7 Puura configs, --wlcanon: --wlcanon 0 --puuraconfig 8
out-ganak-mccomp2324-1294423-0         b92b5c4f CMS subsumption fixes; backbone confl: default
out-ganak-mccomp2324-1294423-1         b92b5c4f CMS subsumption fixes; backbone confl: --puurabackbonemaxconfl 30000
out-ganak-mccomp2324-1294423-2         b92b5c4f CMS subsumption fixes; backbone confl: --puurabackbonemaxconfl 100000
out-ganak-mccomp2324-1294423-3         b92b5c4f CMS subsumption fixes; backbone confl: --puurabackbonemaxconfl 500000
out-ganak-mccomp2324-1296621-0         b92b5c4f CMS regression fix; backbone confl: default
out-ganak-mccomp2324-1296621-1         b92b5c4f CMS regression fix; backbone confl: --puurabackbonemaxconfl 1000000
out-ganak-mccomp2324-1296621-2         b92b5c4f CMS regression fix; backbone confl: --puurabackbonemaxconfl 5000000
out-ganak-mccomp2324-1296621-3         b92b5c4f CMS regression fix; backbone confl: --puurabackbonemaxconfl 10000000
out-ganak-mccomp2324-1299016-0         2e05a88a CMS regression fix: default
out-ganak-mccomp2324-1315264-0         c046e7a4 Arjun backward order/type: --arjunbackworder 46 --arjunbackwtype 1
out-ganak-mccomp2324-1315264-1         c046e7a4 Arjun backward order/type: --arjunbackworder 9 --arjunbackwtype 1
out-ganak-mccomp2324-1315264-2         c046e7a4 Arjun backward order/type: --arjunbackworder 9 --arjunbackwtype 0
out-ganak-mccomp2324-1318712-0         c046e7a4 Arjun backward order fix: --arjunbackworder 9 --arjunbackwtype 1 --prebackbone 1
out-ganak-mccomp2324-1318712-1         c046e7a4 Arjun backward order fix: --arjunbackworder 46 --arjunbackwtype 1
out-ganak-mccomp2324-1318712-2         c046e7a4 Arjun backward order fix: --arjunbackworder 9 --arjunbackwtype 1
out-ganak-mccomp2324-1318712-3         c046e7a4 Arjun backward order fix: --arjunbackworder 9 --arjunbackwtype 0
out-ganak-mccomp2324-1351541-0         b37631de Arjun versions (binary per config) [arjun 7674b322]: default
out-ganak-mccomp2324-1351541-1         b37631de Arjun versions (binary per config) [arjun 4e7ab99e]: default
out-ganak-mccomp2324-1351541-2         b37631de Arjun versions (binary per config) [arjun b695d56d]: default
out-ganak-mccomp2324-1358071-0         b37631de Arjun versions, newer CMS [arjun 7674b322]: default
out-ganak-mccomp2324-1358071-1         b37631de Arjun versions, newer CMS [arjun 4e7ab99e]: default
out-ganak-mccomp2324-1358071-2         b37631de Arjun versions, newer CMS [arjun b695d56d]: default
out-ganak-mccomp2324-1358071-3         b37631de Arjun versions, newer CMS [arjun e937954b]: default
out-ganak-mccomp2324-1373930-0         9b22a43e --bumpreason: default
out-ganak-mccomp2324-1373930-1         9b22a43e --bumpreason: --bumpreason 1
out-ganak-mccomp2324-1452294-0         eda66269 Puura strategy: --puurastrategy 0 --bumpreason 1
out-ganak-mccomp2324-1452294-1         eda66269 Puura strategy: --puurastrategy 1 --bumpreason 1
out-ganak-mccomp2324-1458467-0         eda66269 Puura strategies: --puurastrategy 3
out-ganak-mccomp2324-1458467-1         eda66269 Puura strategies: --puurastrategy 7
out-ganak-mccomp2324-1514564-0         aed9f753 Puura strategies, CadiBack fix: --puurastrategy 3
out-ganak-mccomp2324-1514564-1         aed9f753 Puura strategies, CadiBack fix: --puurastrategy 7
out-ganak-mccomp2324-1517017-0         aed9f753 Puura strategies: --puurastrategy 1
out-ganak-mccomp2324-1517017-1         aed9f753 Puura strategies: --puurastrategy 3
out-ganak-mccomp2324-1517017-2         aed9f753 Puura strategies: --puurastrategy 7
out-ganak-mccomp2324-1517017-3         aed9f753 Puura strategies: --puurastrategy 5
out-ganak-mccomp2324-1635700-0         1e68f2bf baseline: --puurastrategy 1
out-ganak-mccomp2324-1743408-0         3a4a5f82 d-DNNF build; --tdnewcentroid: default
out-ganak-mccomp2324-1743408-1         3a4a5f82 d-DNNF build; --tdnewcentroid: --tdnewcentroid 1
out-ganak-mccomp2324-1747186-0         934d65b6 murmurhash3 cache hash: default
out-ganak-mccomp2324-1755057-0         934d65b6 Arjun budget sweep: default
out-ganak-mccomp2324-1755057-1         934d65b6 Arjun budget sweep: --arjuncmsmult 0.5
out-ganak-mccomp2324-1755057-2         934d65b6 Arjun budget sweep: --arjuncmsmult 0.3
out-ganak-mccomp2324-1755057-3         934d65b6 Arjun budget sweep: --arjuncmsmult 0.2
out-ganak-mccomp2324-1755057-4         934d65b6 Arjun budget sweep: --arjuncmsmult 0.1
out-ganak-mccomp2324-1755057-5         934d65b6 Arjun budget sweep: --puurabackbonemaxconfl 5000
out-ganak-mccomp2324-1755057-6         934d65b6 Arjun budget sweep: --puurabackbonemaxconfl 1000
out-ganak-mccomp2324-1755057-7         934d65b6 Arjun budget sweep: --puurabackbone 0
out-ganak-mccomp2324-1755057-8         934d65b6 Arjun budget sweep: --arjuniter1 1 --arjuniter2 1
out-ganak-mccomp2324-1755057-9         934d65b6 Arjun budget sweep: --arjuniter1 1 --arjuniter2 0
out-ganak-mccomp2324-1755057-10        934d65b6 Arjun budget sweep: --arjunoraclemult 0.3
out-ganak-mccomp2324-1755057-11        934d65b6 Arjun budget sweep: --extraoracle 0
out-ganak-mccomp2324-1755057-12        Arjun budget sweep: FAILED, unknown option --puuraoraclesparsify
out-ganak-mccomp2324-1755057-13        Arjun budget sweep: FAILED, unknown option --puuraoraclesparsify
out-ganak-mccomp2324-1755057-14        934d65b6 Arjun budget sweep: --arjuncmsmult 0.3 --puurabackbonemaxconfl 2000 --extraoracle 0
out-ganak-mccomp2324-1755057-15        934d65b6 Arjun budget sweep: --arjuncmsmult 0.2 --puurabackbone 0 --arjuniter1 1 --arjuniter2 1 --e~
out-ganak-mccomp2324-1755057-16        Arjun budget sweep: FAILED, unknown option --puuraoraclesparsify
out-ganak-mccomp2324-1755057-17        934d65b6 Arjun budget sweep: --arjuncmsmult 0.5 --puurabackbonemaxconfl 5000 --arjuniter2 1
out-ganak-mccomp2324-1755057-18        Arjun budget sweep: FAILED, unknown option --puuraoraclesparsify
out-ganak-mccomp2324-1758343-0         267ee200 Arjun budget/oracle sweep: --arjuncmsmult 0.3 --extraoracle 0 --arjunoraclemult 0.3
out-ganak-mccomp2324-1758343-1         267ee200 Arjun budget/oracle sweep: --arjuncmsmult 0.5 --extraoracle 0 --arjunoraclemult 0.3
out-ganak-mccomp2324-1758343-2         267ee200 Arjun budget/oracle sweep: --arjuncmsmult 0.2 --extraoracle 0
out-ganak-mccomp2324-1758343-3         267ee200 Arjun budget/oracle sweep: --arjuncmsmult 0.2 --extraoracle 0 --arjunoraclemult 0.3
out-ganak-mccomp2324-1758343-4         267ee200 Arjun budget/oracle sweep: --arjuncmsmult 0.2 --arjunbackwmaxc 1000
out-ganak-mccomp2324-1758343-5         267ee200 Arjun budget/oracle sweep: --arjuncmsmult 0.2 --arjunoraclemult 0.3 --arjunbackwmaxc 1000
out-ganak-mccomp2324-1758343-6         267ee200 Arjun budget/oracle sweep: --arjuncmsmult 0.2 --extraoracle 0 --arjunbackwmaxc 5000
out-ganak-mccomp2324-1758343-7         267ee200 Arjun budget/oracle sweep: --arjuncmsmult 0.2 --arjunbackwmaxc 10000
out-ganak-mccomp2324-1758343-8         267ee200 Arjun budget/oracle sweep: --arjuncmsmult 0.2 --arjunbackwmaxc 10000 --extraoracle 0 --arj~
out-ganak-mccomp2324-1758343-9         267ee200 Arjun budget/oracle sweep: --arjuncmsmult 0.05
out-ganak-mccomp2324-1758343-10        267ee200 Arjun budget/oracle sweep: --arjuncmsmult 0.3 --extraoracle 0 --puuraoraclesparsify 0
out-ganak-mccomp2324-1758343-11        267ee200 Arjun budget/oracle sweep: --arjuncmsmult 0.3 --extraoracle 0 --puuraoraclevivif 0 --puura~
out-ganak-mccomp2324-1762059-0         267ee200 Arjun budget sweep: --arjuncmsmult 0.2 --arjunoraclemult 0.3 --arjunbackwmaxc 1000
out-ganak-mccomp2324-1762059-1         267ee200 Arjun budget sweep: --arjuncmsmult 0.1 --arjunoraclemult 0.1 --arjunbackwmaxc 1000
out-ganak-mccomp2324-1762059-2         267ee200 Arjun budget sweep: --arjuncmsmult 0.2 --arjunoraclemult 0.2 --arjunbackwmaxc 500
out-ganak-mccomp2324-1762059-3         267ee200 Arjun budget sweep: --arjuncmsmult 0.1 --arjunoraclemult 0.1 --arjunbackwmaxc 500
out-ganak-mccomp2324-1762059-4         267ee200 Arjun budget sweep: --arjuncmsmult 0.2 --arjunoraclemult 0.3 --arjunbackwmaxc 200
out-ganak-mccomp2324-1762059-5         267ee200 Arjun budget sweep: --arjuncmsmult 0.2 --arjunoraclemult 0.1 --arjunbackwmaxc 100
out-ganak-mccomp2324-1762059-6         267ee200 Arjun budget sweep: --arjuncmsmult 0.1 --arjunoraclemult 0.3 --arjunbackwmaxc 1000
out-ganak-mccomp2324-1762059-7         267ee200 Arjun budget sweep: --arjuncmsmult 0.05 --arjunoraclemult 0.2 --arjunbackwmaxc 100
out-ganak-mccomp2324-1762059-8         267ee200 Arjun budget sweep: --arjuncmsmult 0.1 --arjunoraclemult 0.2 --arjunbackwmaxc 500
out-ganak-mccomp2324-1762059-9         267ee200 Arjun budget sweep: --arjuncmsmult 0.1 --arjunoraclemult 0.1 --arjunbackwmaxc 100
out-ganak-mccomp2324-1762059-10        267ee200 Arjun budget sweep: --arjuncmsmult 0.05 --arjunoraclemult 0.05 --arjunbackwmaxc 50
out-ganak-mccomp2324-1762059-11        267ee200 Arjun budget sweep: --arjuncmsmult 0.1 --arjunoraclemult 0.1 --arjunbackwmaxc 50
out-ganak-mccomp2324-1764514-0         f29050ee TD iters, picosat gate limits: default
out-ganak-mccomp2324-1764514-1         f29050ee TD iters, picosat gate limits: --arjuncmsmult 0.2 --fast --tditers 100
out-ganak-mccomp2324-1764514-2         f29050ee TD iters, picosat gate limits: --arjuncmsmult 0.2 --fast --tditers 200
out-ganak-mccomp2324-1764514-3         f29050ee TD iters, picosat gate limits: --arjuncmsmult 0.2 --fast --tditers 300
out-ganak-mccomp2324-1764514-4         f29050ee TD iters, picosat gate limits: --arjuncmsmult 0.2 --fast --tditers 500
out-ganak-mccomp2324-1764514-5         f29050ee TD iters, picosat gate limits: --arjuncmsmult 0.2 --fast --tditers 300 --tdsteps 10000
out-ganak-mccomp2324-1764514-6         f29050ee TD iters, picosat gate limits: --picosatgatelimk 1500 --picosatconfllim 300
out-ganak-mccomp2324-1764514-7         f29050ee TD iters, picosat gate limits: --picosatgatelimk 1200 --picosatconfllim 200
out-ganak-mccomp2324-1764514-8         f29050ee TD iters, picosat gate limits: --picosatgatelimk 500 --picosatconfllim 100
out-ganak-mccomp2324-1764514-9         f29050ee TD iters, picosat gate limits: --picosatgatelimk 300 --picosatconfllim 100
out-ganak-mccomp2324-1764514-10        f29050ee TD iters, picosat gate limits: --picosatgatelimk 300 --picosatconfllim 50
out-ganak-mccomp2324-1764514-11        f29050ee TD iters, picosat gate limits: --picosatgatelimk 100 --picosatconfllim 100
out-ganak-mccomp2324-1764514-12        f29050ee TD iters, picosat gate limits: --picosatgatelimk 700 --picosatconfllim 100
out-ganak-mccomp2324-1764514-13        f29050ee TD iters, picosat gate limits: --picosatgatelimk 10 --picosatconfllim 100
out-ganak-mccomp2324-1764514-14        f29050ee TD iters, picosat gate limits: --picosatgatelimk 10 --picosatconfllim 50
out-ganak-mccomp2324-1783906-0         0b4881b4 best-so-far baseline: default
out-ganak-mccomp2324-1783906-1         5b58d853 best-so-far baseline: default
out-ganak-mccomp2324-1783926-0         0b4881b4 --fast, TD iters: --fast --tditers 300 --arjunextendmaxconfl 10000
out-ganak-mccomp2324-1783926-1         0b4881b4 --fast, TD iters: --fast --tditers 200 --arjunextendmaxconfl 3000
out-ganak-mccomp2324-1783926-2         0b4881b4 --fast, TD iters: --fast --tditers 100 --arjunextendmaxconfl 3000
out-ganak-mccomp2324-1783926-3         0b4881b4 --fast, TD iters: --fast --tditers 80 --arjunextendmaxconfl 1000
out-ganak-mccomp2324-1812040-0         36244930 Arjun+TD budget sweep: --arjuncmsmult 0.1 --arjunoraclemult 0.1 --arjunbackwmaxc 50 --tdit~
out-ganak-mccomp2324-1812040-1         36244930 Arjun+TD budget sweep: --arjuncmsmult 0.1 --arjunoraclemult 0.05 --arjunbackwmaxc 50 --tdi~
out-ganak-mccomp2324-1812040-2         36244930 Arjun+TD budget sweep: --arjuncmsmult 0.05 --arjunoraclemult 0.05 --arjunbackwmaxc 30 --td~
out-ganak-mccomp2324-1812040-3         36244930 Arjun+TD budget sweep: --puurabackbone 0 --arjuncmsmult 0.1 --arjunoraclemult 0.1 --arjunb~
out-ganak-mccomp2324-1812040-4         36244930 Arjun+TD budget sweep: --puurabackbone 0 --arjuncmsmult 0.05 --arjunoraclemult 0.05 --arju~
out-ganak-mccomp2324-1812040-5         36244930 Arjun+TD budget sweep: --arjuncmsmult 0.05 --arjunoraclemult 0.05 --arjunbackwmaxc 50 --td~
out-ganak-mccomp2324-1812040-6         36244930 Arjun+TD budget sweep: --arjuncmsmult 0.05 --arjunoraclemult 0.03 --arjunbackwmaxc 30 --td~
out-ganak-mccomp2324-1812040-7         36244930 Arjun+TD budget sweep: --arjuncmsmult 0.03 --arjunoraclemult 0.03 --arjunbackwmaxc 20 --td~
out-ganak-mccomp2324-1812040-8         36244930 Arjun+TD budget sweep: --arjuncmsmult 0.03 --arjunoraclemult 0.02 --arjunbackwmaxc 20 --td~
out-ganak-mccomp2324-1812040-9         36244930 Arjun+TD budget sweep: --arjuncmsmult 0.02 --arjunoraclemult 0.02 --arjunbackwmaxc 15 --td~
out-ganak-mccomp2324-1812040-10        36244930 Arjun+TD budget sweep: --puurabackbone 0 --arjuncmsmult 0.03 --arjunoraclemult 0.03 --arju~
out-ganak-mccomp2324-1812040-11        36244930 Arjun+TD budget sweep: --puurabackbonemaxconfl 5000 --arjuncmsmult 0.05 --arjunoraclemult ~
out-ganak-mccomp2324-1812040-12        36244930 Arjun+TD budget sweep: --puurabackbonemaxconfl 2000 --arjuncmsmult 0.03 --arjunoraclemult ~
out-ganak-mccomp2324-1812040-13        36244930 Arjun+TD budget sweep: --puurabackbone 0 --arjuncmsmult 0.02 --arjunoraclemult 0.02 --arju~
out-ganak-mccomp2324-1812040-14        36244930 Arjun+TD budget sweep: --puurabackbone 0 --arjuncmsmult 0.05 --arjunoraclemult 0.05 --arju~
out-ganak-mccomp2324-1812040-15        36244930 Arjun+TD budget sweep: --arjuncmsmult 0.02 --arjunoraclemult 0.02 --arjunbackwmaxc 15 --td~
out-ganak-mccomp2324-1812040-16        36244930 Arjun+TD budget sweep: --puurabackbone 0 --arjuncmsmult 0.02 --arjunoraclemult 0.02 --arju~
out-ganak-mccomp2324-1812040-17        36244930 Arjun+TD budget sweep: --arjuncmsmult 0.05 --arjunoraclemult 0.05 --arjunbackwmaxc 30 --td~
out-ganak-mccomp2324-1812040-18        36244930 Arjun+TD budget sweep: --puurabackbone 0 --arjuncmsmult 0.03 --arjunoraclemult 0.03 --arju~
out-ganak-mccomp2324-1812431-0         0b4881b4 Arjun+TD budget sweep: --arjuncmsmult 0.1 --arjunoraclemult 0.1 --arjunbackwmaxc 50 --tdit~
out-ganak-mccomp2324-1812431-1         0b4881b4 Arjun+TD budget sweep: --arjuncmsmult 0.1 --arjunoraclemult 0.1 --arjunbackwmaxc 50 --tdit~
out-ganak-mccomp2324-1812431-2         0b4881b4 Arjun+TD budget sweep: --arjuncmsmult 0.1 --arjunoraclemult 0.1 --arjunbackwmaxc 50 --tdit~
out-ganak-mccomp2324-1812431-3         0b4881b4 Arjun+TD budget sweep: --arjuncmsmult 0.1 --arjunoraclemult 0.1 --arjunbackwmaxc 50 --tdit~
out-ganak-mccomp2324-1812431-4         0b4881b4 Arjun+TD budget sweep: --arjuncmsmult 0.1 --arjunoraclemult 0.1 --arjunbackwmaxc 50 --tdit~
out-ganak-mccomp2324-1812431-5         0b4881b4 Arjun+TD budget sweep: --arjuncmsmult 0.1 --arjunoraclemult 0.1 --arjunbackwmaxc 50 --tdit~
out-ganak-mccomp2324-1812431-6         0b4881b4 Arjun+TD budget sweep: --arjuncmsmult 0.1 --arjunoraclemult 0.1 --arjunbackwmaxc 50 --tdit~
out-ganak-mccomp2324-1812431-7         0b4881b4 Arjun+TD budget sweep: --arjuncmsmult 0.1 --arjunoraclemult 0.1 --arjunbackwmaxc 50 --tdit~
out-ganak-mccomp2324-1812431-8         0b4881b4 Arjun+TD budget sweep: --arjuncmsmult 0.1 --arjunoraclemult 0.1 --arjunbackwmaxc 50 --tdit~
out-ganak-mccomp2324-1812683-0         0b4881b4 TD/cache/act variants: --arjuncmsmult 0.1 --arjunoraclemult 0.1 --arjunbackwmaxc 50 --tdit~
out-ganak-mccomp2324-1812683-1         0b4881b4 TD/cache/act variants: --arjuncmsmult 0.1 --arjunoraclemult 0.1 --arjunbackwmaxc 50 --tdit~
out-ganak-mccomp2324-1812683-2         0b4881b4 TD/cache/act variants: --arjuncmsmult 0.1 --arjunoraclemult 0.1 --arjunbackwmaxc 50 --tdit~
out-ganak-mccomp2324-1812683-3         0b4881b4 TD/cache/act variants: --arjuncmsmult 0.1 --arjunoraclemult 0.05 --arjunbackwmaxc 50 --tdi~
out-ganak-mccomp2324-1812683-4         0b4881b4 TD/cache/act variants: --arjuncmsmult 0.1 --arjunoraclemult 0.1 --arjunbackwmaxc 50 --td 0~
out-ganak-mccomp2324-1812683-5         0b4881b4 TD/cache/act variants: --arjuncmsmult 0.1 --arjunoraclemult 0.1 --arjunbackwmaxc 50 --tdit~
out-ganak-mccomp2324-1812683-6         0b4881b4 TD/cache/act variants: --arjuncmsmult 0.1 --arjunoraclemult 0.1 --arjunbackwmaxc 50 --tdit~
out-ganak-mccomp2324-1812683-7         0b4881b4 TD/cache/act variants: --arjuncmsmult 0.1 --arjunoraclemult 0.1 --arjunbackwmaxc 50 --tdit~
out-ganak-mccomp2324-1812683-8         0b4881b4 TD/cache/act variants: --arjuncmsmult 0.1 --arjunoraclemult 0.1 --arjunbackwmaxc 50 --tdit~
out-ganak-mccomp2324-1817408-0         fef0839b baseline: default
out-ganak-mccomp2324-1835807-0         0b4881b4 --rdbclstarget: --rdbclstarget 5000
out-ganak-mccomp2324-1835807-1         0b4881b4 --rdbclstarget: --rdbclstarget 15000
out-ganak-mccomp2324-1835807-2         0b4881b4 --rdbclstarget: --rdbclstarget 20000
out-ganak-mccomp2324-2248208-0         723e77f9 complex fields moved: default
out-ganak-mccomp2324-2275842-0         d84db6b9 Puura BVE options: default
out-ganak-mccomp2324-2275842-1         d84db6b9 Puura BVE options: --iter2grow 0 --distillremlevel 1 --bveocclim 100 --bveclsmaxsz 100
out-ganak-mccomp2324-2275842-2         d84db6b9 Puura BVE options: --iter2grow 0
out-ganak-mccomp2324-2304308-0         da96e0de --iter2grow, --cnfrw: --iter2grow 0 --cnfrw 2
out-ganak-mccomp2324-2304308-1         da96e0de --iter2grow, --cnfrw: --iter2grow 0
out-ganak-mccomp2324-2304308-2         da96e0de --iter2grow, --cnfrw: --iter2grow 6
out-ganak-mccomp2324-2304308-3         da96e0de --iter2grow, --cnfrw: --iter2grow 0 --iter2growlarge 6
out-ganak-mccomp2324-2304308-4         da96e0de --iter2grow, --cnfrw: --iter2grow 0 --iter2growlarge 16
out-ganak-mccomp2324-2304308-5         da96e0de --iter2grow, --cnfrw: --iter2grow 0 --iter2growlarge 6 --puurabackbonemaxconfl 2000000
out-ganak-mccomp2324-2312282-0         1b2c7435 iter2grow/cnfrw recheck: default
out-ganak-mccomp2324-2312282-1         1b2c7435 iter2grow/cnfrw recheck: --iter2growlargevars 10000
out-ganak-mccomp2324-2312282-2         1b2c7435 iter2grow/cnfrw recheck: --cnfrw 2
out-ganak-mccomp2324-2312282-3         da96e0de iter2grow/cnfrw recheck: --iter2grow 0 --iter2growlarge 16
out-ganak-mccomp2324-2312282-4         d84db6b9 iter2grow/cnfrw recheck: --iter2grow 0
out-ganak-mccomp2324-2329268-0         5e4afe5e --iter2growlargevars: default
out-ganak-mccomp2324-2329268-1         5e4afe5e --iter2growlargevars: --iter2growlargevars 20000
out-ganak-mccomp2324-2345011-0         d4fb5413 new treedecomp: default
out-ganak-mccomp2324-2345011-1         d4fb5413 new treedecomp: --tditers 2700 --tdsteps 300000
out-ganak-mccomp2324-2345011-2         d4fb5413 new treedecomp: --tdsplitwpct 100
out-ganak-mccomp2324-2357294-0         9dc158af --tdflatpct: --tdflatpct 0
out-ganak-mccomp2324-2357294-1         9dc158af --tdflatpct: default
out-ganak-mccomp2324-2357294-2         9dc158af --tdflatpct: --tdflatpct 40
out-ganak-mccomp2324-2357294-3         9dc158af --tdflatpct: --tdflatpct 65
out-ganak-mccomp2324-2357294-4         9dc158af --tdflatpct: --tdflatpct 0 --tdminw 2
out-ganak-mccomp2324-2357294-5         9dc158af --tdflatpct: --tdindtoppct 50
out-ganak-mccomp2324-2359115-0         01697f44 --cnfrw variants, BVE planner: default
out-ganak-mccomp2324-2359115-1         01697f44 --cnfrw variants, BVE planner: --cnfrw 2
out-ganak-mccomp2324-2359115-2         01697f44 --cnfrw variants, BVE planner: --cnfrw 2 --cnfrwkary 0
out-ganak-mccomp2324-2359115-3         01697f44 --cnfrw variants, BVE planner: --cnfrw 2 --cnfrwnowiden 6
out-ganak-mccomp2324-2359115-4         01697f44 --cnfrw variants, BVE planner: --bveplanner 1
out-ganak-mccomp2324-2359115-5         01697f44 --cnfrw variants, BVE planner: --bvecanonties 1
out-ganak-mccomp2324-2362983-0         7be122eb --cnfrw, --cutvars: default
out-ganak-mccomp2324-2362983-1         7be122eb --cnfrw, --cutvars: --cnfrw 2 --cnfrwedgegrow 0 --cnfrwpg 0
out-ganak-mccomp2324-2362983-2         7be122eb --cnfrw, --cutvars: --cnfrw 2 --cnfrwedgegrow 0
out-ganak-mccomp2324-2362983-3         7be122eb --cnfrw, --cutvars: --cnfrw 2 --cnfrwpg 0
out-ganak-mccomp2324-2362983-4         7be122eb --cnfrw, --cutvars: --cnfrw 2 --cnfrwedgegrow 20 --cnfrwpg 0
out-ganak-mccomp2324-2362983-5         7be122eb --cnfrw, --cutvars: --cutvars 1
out-ganak-mccomp2324-2362983-6         7be122eb --cnfrw, --cutvars: --cutvars 1 --cutw 50
out-ganak-mccomp2324-2362983-7         7be122eb --cnfrw, --cutvars: --cutvars 1 --cutw 50 --cutminvars 100
out-ganak-mccomp2324-2362983-8         7be122eb --cnfrw, --cutvars: --cutvars 1 --cutw 50 --cutminvars 1000
out-ganak-mccomp2324-2366186-0         62d1424d --tdnewcentroid, --tddensepct: default
out-ganak-mccomp2324-2366186-1         62d1424d --tdnewcentroid, --tddensepct: --tdnewcentroid 1
out-ganak-mccomp2324-2366186-2         62d1424d --tdnewcentroid, --tddensepct: --tdnewcentroid 1 --tddensepct 100
out-ganak-mccomp2324-2366186-3         62d1424d --tdnewcentroid, --tddensepct: --tddensepct 100
out-ganak-mccomp2324-2423773-0         7dbc5324 updated CMS: default
out-ganak-mccomp2324-2425144-0         5e7f54dc CMS perf fix; CMS options: default
out-ganak-mccomp2324-2425144-1         5e7f54dc CMS perf fix; CMS options: --shufflevars 1
out-ganak-mccomp2324-2425144-2         5e7f54dc CMS perf fix; CMS options: --arjuncmsabsbudgetmult 0.3
out-ganak-mccomp2324-2425144-3         5e7f54dc CMS perf fix; CMS options: --arjuncmssweep 1
out-ganak-mccomp2324-2425144-4         5e7f54dc CMS perf fix; CMS options: --arjuncmsdistillbinsingle 0
out-ganak-mccomp2324-2449947-0         2cc5da62 CMS congruence/sweep/absbudget: default
out-ganak-mccomp2324-2449947-1         2cc5da62 CMS congruence/sweep/absbudget: --arjuncmssweep 2 --arjuncmsabsbudgetmult 2
out-ganak-mccomp2324-2449947-2         2cc5da62 CMS congruence/sweep/absbudget: --arjuncmsabsbudgetmult 2
out-ganak-mccomp2324-2449947-3         2cc5da62 CMS congruence/sweep/absbudget: --arjuncmssweep 2
out-ganak-mccomp2324-2449947-4         2cc5da62 CMS congruence/sweep/absbudget: --arjuncmscongruence 1
out-ganak-mccomp2324-2449947-5         2cc5da62 CMS congruence/sweep/absbudget: --arjuncmscongruence 1 --arjuncmssweep 2 --arjuncmsabsbudg~
out-ganak-mccomp2324-2449947-6         2cc5da62 CMS congruence/sweep/absbudget: --arjuncmscongruence 1 --arjuncmsabsbudgetmult 2
out-ganak-mccomp2324-2449947-7         2cc5da62 CMS congruence/sweep/absbudget: --arjuncmscongruence 1 --arjuncmssweep 2
out-ganak-mccomp2324-2531742-0         c78b828b --prebackbone: default
out-ganak-mccomp2324-2531742-1         c78b828b --prebackbone: --prebackbone 1 --prebackbonemaxconfl -1
out-ganak-mccomp2324-2531742-2         c78b828b --prebackbone: --prebackbone 1 --prebackbonemaxconfl 20000
out-ganak-mccomp2324-2531742-3         c78b828b --prebackbone: --prebackbone 1 --prebackbonemaxconfl 5000
out-ganak-mccomp2324-2535065-0         f12c43b9 --bvetieminocc: --bvetieminocc 0
out-ganak-mccomp2324-2535065-1         f12c43b9 --bvetieminocc: --bvetieminocc 1
out-ganak-mccomp2324-2634304-0         734fce79 cover drop: --coverdrop 0
out-ganak-mccomp2324-2634304-1         734fce79 cover drop: default
out-ganak-mccomp2324-2634304-2         734fce79 cover drop: --coverdrop 1000
out-ganak-mccomp2324-2634304-3         734fce79 cover drop: --coverdrop 5000
out-ganak-mccomp2324-2634304-4         734fce79 cover drop: --coverdrop 1000 --coverdropcubes 10000
out-ganak-mccomp2324-2634304-5         734fce79 cover drop: --coverdropw 0
out-ganak-mccomp2324-2638326-0         734fce79 cover drop, refactored: --coverdrop 1000 --coverdropcubes 100000
out-ganak-mccomp2324-2638326-1         734fce79 cover drop, refactored: --coverdrop 2000 --coverdropcubes 10000
out-ganak-mccomp2324-2638326-2         734fce79 cover drop, refactored: --coverdrop 1000 --coverdropcubes 10000 --coverdropw 0
out-ganak-mccomp2324-2638326-3         734fce79 cover drop, refactored: --coverdrop 10000 --coverdropcubes 1000000
out-ganak-mccomp2324-2638326-4         734fce79 cover drop, refactored: --coverdrop 5000 --coverdropcubes 100000
out-ganak-mccomp2324-2791823-0         18ebcdb4 cover drop SLS/minimisation: --coverdrop 1000 --coverdropcubes 100000
out-ganak-mccomp2324-2791823-1         18ebcdb4 cover drop SLS/minimisation: --coverdrop 1000 --coverdropcubes 100000 --coverdropsls 100 -~
out-ganak-mccomp2324-2791823-2         18ebcdb4 cover drop SLS/minimisation: --coverdrop 10000 --coverdropcubes 1000000
out-ganak-mccomp2324-2791823-3         18ebcdb4 cover drop SLS/minimisation: --coverdrop 10000 --coverdropcubes 1000000 --coverdropsls 100~
out-ganak-mccomp2324-2799164-0         cbdb48bb dynamic BCE: --bce 0
out-ganak-mccomp2324-2799164-1         cbdb48bb dynamic BCE: --bce 1
out-ganak-mccomp2324-2799164-2         cbdb48bb dynamic BCE: --bce 1 --bceocclim 1000
out-ganak-mccomp2324-2799164-3         cbdb48bb dynamic BCE: --bce 1 --bceocclim 100000
out-ganak-mccomp2324-2827345-0         6f9415d6 --puurabackbonelucky: default
out-ganak-mccomp2324-2827345-1         6f9415d6 --puurabackbonelucky: --puurabackbonelucky 0
out-ganak-mccomp2324-2872197-0         dd6b349f denser comp cache: default
out-ganak-mccomp2324-2872197-1         9829f337 denser comp cache: default
out-ganak-mccomp2324-2887638-0         7bbc3896 vivif rework: default
out-ganak-mccomp2324-2887638-1         7bbc3896 vivif rework: --vivifinst 1
out-ganak-mccomp2324-2890750-0         1ea1c164 vivif subs/impl: default
out-ganak-mccomp2324-2890750-1         1ea1c164 vivif subs/impl: --vivifsubs 0
out-ganak-mccomp2324-2890750-2         1ea1c164 vivif subs/impl: --vivifimpl 1
out-ganak-mccomp2324-2893602-0         0b4d9bda --bjdefer, restarts, sweeps: --bjdefer 0
out-ganak-mccomp2324-2893602-1         0b4d9bda --bjdefer, restarts, sweeps: default
out-ganak-mccomp2324-2893602-1-4.tar.xz archive of the same batch's logs
out-ganak-mccomp2324-2893602-2         0b4d9bda --bjdefer, restarts, sweeps: --restart 1
out-ganak-mccomp2324-2893602-3         0b4d9bda --bjdefer, restarts, sweeps: --actscorediv 10
out-ganak-mccomp2324-2893602-4         926aef1f --bjdefer, restarts, sweeps: --frontierstates 8192 --groupedsweep 1
out-ganak-mccomp2324-2898948-0         33e5bca7 develop; sweep profiling: default
out-ganak-mccomp2324-2898948-1         e17ca8b0 develop; sweep profiling: --threads 1 --prob 0 --frontierstates 8192 --frontierminvars 4 -~
out-ganak-mccomp2324-2898948-1.tar.xz  archive of the same batch's logs
out-ganak-mccomp2324-2906509-0         afd6b931 --symm (colorcnt default): default
out-ganak-mccomp2324-2906509-1         afd6b931 --symm (colorcnt default): --symm 2
out-ganak-mccomp2324-2906509-2         afd6b931 --symm (colorcnt default): --symm 3
out-ganak-mccomp2324-2916601-0         08246439 table counters (sweeps): default
out-ganak-mccomp2324-2916601-1         6ac92eab table counters (sweeps): default
out-ganak-mccomp2324-2916601-1-4.tar.xz archive of the same batch's logs
out-ganak-mccomp2324-2916601-2         6ac92eab table counters (sweeps): --frontierstates 8192
out-ganak-mccomp2324-2916601-3         6ac92eab table counters (sweeps): --frontierstates 8192 --frontierminvars 16
out-ganak-mccomp2324-2916601-4         6ac92eab table counters (sweeps): --frontierstates 8192 --groupedsweep 1
out-ganak-mccomp2324-2939082-0         0ecfdd98 BuDDy cost models: --buddy 0
out-ganak-mccomp2324-2939082-1         0ecfdd98 BuDDy cost models: --buddy 1 --buddycost 0 --buddyexplorecost 0
out-ganak-mccomp2324-2939082-2         0ecfdd98 BuDDy cost models: --buddy 1 --buddycost 1
out-ganak-mccomp2324-2939082-3         0ecfdd98 BuDDy cost models: --buddy 1 --buddycost 2
out-ganak-mccomp2324-2939082-4         0ecfdd98 BuDDy cost models: --buddy 1 --buddycost 3
out-ganak-mccomp2324-2963257-0         b455de67 weighted table counters [800 files]: default
out-ganak-mccomp2324-2963257-1         b455de67 weighted table counters [800 files]: --frontierfieldstates 1024
out-ganak-mccomp2324-2963257-2         b455de67 weighted table counters [800 files]: --frontierfieldstates 256
out-ganak-mccomp2324-2963257-3         b455de67 weighted table counters [800 files]: --frontierstates 0 --groupedsweep 0
out-ganak-mccomp2324-2971543-0         17e15d84 table-counter cost model [800 files]: default
out-ganak-mccomp2324-2971543-1         17e15d84 table-counter cost model [800 files]: --frontiercostmargin 2
out-ganak-mccomp2324-2971543-2         17e15d84 table-counter cost model [800 files]: --frontiercostmargin 6
out-ganak-mccomp2324-2971543-3         17e15d84 table-counter cost model [800 files]: --frontierstates 0 --groupedsweep 0
out-ganak-mccomp2324-2983429-0         09e5ad5d sweeps + BuDDy merged: default
out-ganak-mccomp2324-2983429-1         09e5ad5d sweeps + BuDDy merged: --frontierstates 0 --groupedsweep 0
out-ganak-mccomp2324-3033240-0         ae2780f0 hyper-cut (slow GMP): --hc 0
out-ganak-mccomp2324-3033240-1         ae2780f0 hyper-cut (slow GMP): default
out-ganak-mccomp2324-3033240-2         ae2780f0 hyper-cut (slow GMP): --hcdepth 2
out-ganak-mccomp2324-3033240-3         ae2780f0 hyper-cut (slow GMP): --hcdepth 8
out-ganak-mccomp2324-3033240-4         ae2780f0 hyper-cut (slow GMP): --hc 4
out-ganak-mccomp2324-3035917-0         e5d57d8a --hcrecut [374 files]: default
out-ganak-mccomp2324-3035917-1         e5d57d8a --hcrecut [374 files]: --hcrecut 1
out-ganak-mccomp2324-3035917-2         e5d57d8a --hcrecut [374 files]: --hcrecut 1 --hcrecutlev 5
out-ganak-mccomp2324-3035917-3         e5d57d8a --hcrecut [374 files]: --hcrecut 1 --hcrecutlev 20
out-ganak-mccomp2324-3035917-4         e5d57d8a --hcrecut [374 files]: --hcrecut 1 --hcrecutmin 150
out-ganak-mccomp2324-3035917-5         e5d57d8a --hcrecut [374 files]: --hcrecut 1 --hcrecutmin 2000
out-ganak-mccomp2324-3035917-6         e5d57d8a --hcrecut [374 files]: --hcrecut 1 --hcrecutw 20
out-ganak-mccomp2324-3035917-7         e5d57d8a --hcrecut [374 files]: --hcrecut 1 --hcrecutpins 50000000
out-ganak-mccomp2324-3055089-0         4697e17e --tiebreak: default
out-ganak-mccomp2324-3055089-1         4697e17e --tiebreak: --tiebreak 1
out-ganak-mccomp2324-3055089-2         4697e17e --tiebreak: --tiebreak 2
out-ganak-mccomp2324-3055089-3         4697e17e --tiebreak: --tiebreak 3
out-ganak-mccomp2324-3055089-4         4697e17e --tiebreak: --tiebreak 4
out-ganak-mccomp2324-3055089-5         4697e17e --tiebreak: --tiebreak 5
out-ganak-mccomp2324-3079065-0         b628fa50 (CMS 1a631202: oracle bitset cache, export fix): default
out-ganak-mccomp2324-3079065-1         b628fa50 (CMS 1a631202): --arjunoracleskipbins 1
out-ganak-mccomp2324-3088014-0         c7b5bc17 (CMS 089ef7a2, oracle-sparsify-unsat merged): default
```
