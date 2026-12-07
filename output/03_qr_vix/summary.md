# Step 3 (4.3): daily quantile regression, FF5 + VIX x SMB

Sample 1990-01-03 to 2026-09-30, D = 1[VIX(t-1) > 25]. Two interaction models: exactly FF5 + D x SMB, and with the D main effect added. Block bootstrap over dates (block 21 days, B = 200), all portfolios resampled on the same days; cross-portfolio averages.

## Size/BM 25
### Base QR, average coefficient by quantile
| param   |   0.05 |   0.25 |    0.5 |   0.75 |   0.95 |
|:--------|-------:|-------:|-------:|-------:|-------:|
| const   | -0.573 | -0.199 | -0.002 |  0.198 |  0.579 |
| Mkt-RF  |  1.012 |  1.009 |  1.011 |  1.015 |  1.022 |
| SMB     |  0.614 |  0.606 |  0.602 |  0.607 |  0.615 |
| HMLO    |  0.209 |  0.204 |  0.208 |  0.216 |  0.23  |
| RMW     | -0.037 | -0.035 | -0.028 | -0.023 | -0.022 |
| CMA     |  0.218 |  0.184 |  0.184 |  0.198 |  0.23  |

### FF5 + VIX x SMB: gamma(tau)
|   tau |    coef |   boot_se |       t |
|------:|--------:|----------:|--------:|
|  0.05 |  0.0113 |    0.0182 |  0.6235 |
|  0.25 |  0.0072 |    0.0116 |  0.6237 |
|  0.5  |  0.0082 |    0.0097 |  0.8436 |
|  0.75 | -0.007  |    0.0113 | -0.6162 |
|  0.95 | -0.0468 |    0.0235 | -1.9925 |

### FF5 + VIX x SMB: tests
| test                                                        |   estimate |   boot_se |        t |        p |
|:------------------------------------------------------------|-----------:|----------:|---------:|---------:|
| gamma(SMB x VIX): q95 - q05                                 |    -0.0581 |    0.0317 |  -1.8355 |   0.0664 |
| gamma(SMB x VIX): q75 - q25                                 |    -0.0142 |    0.012  |  -1.183  |   0.2368 |
| gamma equal at all 5 quantiles (Wald chi2(4))               |     9.8143 |  nan      | nan      |   0.0437 |
| SMB loading q95 - q05, base model                           |     0.0008 |    0.0141 |   0.0583 |   0.9535 |
| SMB loading q95 - q05, calm days                            |     0.0288 |    0.0224 |   1.2853 |   0.1987 |
| SMB loading q95 - q05, high-VIX days (b + g)                |    -0.0293 |    0.0192 |  -1.5303 |   0.1259 |
| base spread minus calm-day spread (SMB, q95 - q05)          |    -0.028  |    0.0143 |  -1.9593 |   0.0501 |
| share of portfolios rejecting gamma(q95) = gamma(q05) at 5% |     0.08   |  nan      | nan      | nan      |

### FF5 + D + VIX x SMB: gamma(tau)
|   tau |    coef |   boot_se |       t |
|------:|--------:|----------:|--------:|
|  0.05 |  0.001  |    0.0211 |  0.0455 |
|  0.25 |  0.009  |    0.0114 |  0.7913 |
|  0.5  |  0.0089 |    0.0096 |  0.9267 |
|  0.75 | -0.0082 |    0.011  | -0.7468 |
|  0.95 | -0.0456 |    0.022  | -2.0718 |

### FF5 + D + VIX x SMB: tests
| test                                                        |   estimate |   boot_se |        t |        p |
|:------------------------------------------------------------|-----------:|----------:|---------:|---------:|
| gamma(SMB x VIX): q95 - q05                                 |    -0.0465 |    0.0293 |  -1.5896 |   0.1119 |
| gamma(SMB x VIX): q75 - q25                                 |    -0.0172 |    0.0104 |  -1.6592 |   0.0971 |
| gamma equal at all 5 quantiles (Wald chi2(4))               |    10.8503 |  nan      | nan      |   0.0283 |
| SMB loading q95 - q05, base model                           |     0.0008 |    0.0141 |   0.0583 |   0.9535 |
| SMB loading q95 - q05, calm days                            |     0.0259 |    0.019  |   1.3655 |   0.1721 |
| SMB loading q95 - q05, high-VIX days (b + g)                |    -0.0206 |    0.0188 |  -1.0967 |   0.2728 |
| base spread minus calm-day spread (SMB, q95 - q05)          |    -0.0251 |    0.0122 |  -2.0582 |   0.0396 |
| share of portfolios rejecting gamma(q95) = gamma(q05) at 5% |     0.12   |  nan      | nan      | nan      |

## Industry 49
### Base QR, average coefficient by quantile
| param   |   0.05 |   0.25 |    0.5 |   0.75 |   0.95 |
|:--------|-------:|-------:|-------:|-------:|-------:|
| const   | -1.479 | -0.497 | -0.013 |  0.484 |  1.502 |
| Mkt-RF  |  0.993 |  0.978 |  0.975 |  0.982 |  1.015 |
| SMB     |  0.279 |  0.27  |  0.26  |  0.263 |  0.275 |
| HMLO    |  0.081 |  0.107 |  0.118 |  0.12  |  0.145 |
| RMW     |  0.18  |  0.166 |  0.17  |  0.185 |  0.259 |
| CMA     |  0.207 |  0.219 |  0.23  |  0.239 |  0.229 |

### FF5 + VIX x SMB: gamma(tau)
|   tau |    coef |   boot_se |       t |
|------:|--------:|----------:|--------:|
|  0.05 |  0.0886 |    0.0357 |  2.481  |
|  0.25 |  0.0566 |    0.0179 |  3.1539 |
|  0.5  |  0.0499 |    0.0138 |  3.6154 |
|  0.75 |  0.0267 |    0.0183 |  1.4563 |
|  0.95 | -0.0361 |    0.0389 | -0.9285 |

### FF5 + VIX x SMB: tests
| test                                                        |   estimate |   boot_se |        t |        p |
|:------------------------------------------------------------|-----------:|----------:|---------:|---------:|
| gamma(SMB x VIX): q95 - q05                                 |    -0.1248 |    0.065  |  -1.9199 |   0.0549 |
| gamma(SMB x VIX): q75 - q25                                 |    -0.0299 |    0.0247 |  -1.2116 |   0.2257 |
| gamma equal at all 5 quantiles (Wald chi2(4))               |     6.0187 |  nan      | nan      |   0.1978 |
| SMB loading q95 - q05, base model                           |    -0.0038 |    0.0303 |  -0.125  |   0.9005 |
| SMB loading q95 - q05, calm days                            |     0.0551 |    0.0434 |   1.2695 |   0.2043 |
| SMB loading q95 - q05, high-VIX days (b + g)                |    -0.0697 |    0.0441 |  -1.5802 |   0.1141 |
| base spread minus calm-day spread (SMB, q95 - q05)          |    -0.0589 |    0.0289 |  -2.0353 |   0.0418 |
| share of portfolios rejecting gamma(q95) = gamma(q05) at 5% |     0.0816 |  nan      | nan      | nan      |

### FF5 + D + VIX x SMB: gamma(tau)
|   tau |    coef |   boot_se |       t |
|------:|--------:|----------:|--------:|
|  0.05 |  0.0797 |    0.0338 |  2.3561 |
|  0.25 |  0.0557 |    0.0176 |  3.1691 |
|  0.5  |  0.0485 |    0.0138 |  3.5093 |
|  0.75 |  0.0293 |    0.0166 |  1.7609 |
|  0.95 | -0.0514 |    0.0388 | -1.3249 |

### FF5 + D + VIX x SMB: tests
| test                                                        |   estimate |   boot_se |        t |        p |
|:------------------------------------------------------------|-----------:|----------:|---------:|---------:|
| gamma(SMB x VIX): q95 - q05                                 |    -0.1311 |    0.0579 |  -2.2647 |   0.0235 |
| gamma(SMB x VIX): q75 - q25                                 |    -0.0265 |    0.0201 |  -1.3158 |   0.1882 |
| gamma equal at all 5 quantiles (Wald chi2(4))               |     7.9416 |  nan      | nan      |   0.0937 |
| SMB loading q95 - q05, base model                           |    -0.0038 |    0.0303 |  -0.125  |   0.9005 |
| SMB loading q95 - q05, calm days                            |     0.0558 |    0.0377 |   1.4797 |   0.139  |
| SMB loading q95 - q05, high-VIX days (b + g)                |    -0.0753 |    0.0423 |  -1.7818 |   0.0748 |
| base spread minus calm-day spread (SMB, q95 - q05)          |    -0.0596 |    0.0276 |  -2.1603 |   0.0307 |
| share of portfolios rejecting gamma(q95) = gamma(q05) at 5% |     0.0408 |  nan      | nan      | nan      |
