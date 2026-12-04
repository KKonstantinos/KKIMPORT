meds <- list(
  BETABLOCKERS     = c("^C07|^C09BX",                              "NOTRELEVANT"),
  CCB              = c("^C08|^C07F|^C09BB|^C09DB",                 "NOTRELEVANT"),
  ACEI             = c("^C09A|^C09B",                              "NOTRELEVANT"),
  ARB              = c("^C09C|^C09D",                              "^C09DX04"),
  ARNI             = c("^C09DX04",                                 "NOTRELEVANT"),
  MRA              = c("^C03DA",                                   "NOTRELEVANT"),
  SGLT2I           = c("^A10BK",                                   "NOTRELEVANT"),
  THIAZIDES        = c("^C03A|^C07B|^C07D|^C09XA52|^C03EA01",      "NOTRELEVANT"),
  LOOP_DIURETICS   = c("^C03C|^C03EB01|^C03EB02",                  "NOTRELEVANT"),
  DIGOXIN          = c("^C01AA05",                                 "NOTRELEVANT"),
  SOTALOL          = c("^C07AA07|^C07FX02|^C07BA07",               "NOTRELEVANT"),
  AMIODARONE       = c("^C01BD01",                                 "NOTRELEVANT"),
  DRONEDARONE      = c("^C01BD07",                                 "NOTRELEVANT"),
  FLECAINIDE       = c("^C01BC04",                                 "NOTRELEVANT"),
  DISOPYRAMID      = c("^C01BA03",                                 "NOTRELEVANT"),
  OAC              = c("^B01AA03|^B01AE07|^B01AF",                 "NOTRELEVANT"),
  ANTIDIABETICS    = c("^A10",                                     "NOTRELEVANT"),
  LIPID_LOWERING   = c("^C10",                                     "NOTRELEVANT"),
  ASA              = c("^B01AC06|^N02BA01",                        "NOTRELEVANT"),
  ADP_INHIBITORS   = c("^B01AC04|^B01AC22|^B01AC24",               "NOTRELEVANT")
)

for (nm in names(meds)) {
  get_medication_all_EX(NAME        = nm,
                        ICD_CODE    = meds[[nm]][1],
                        ICD_CODE_EX = meds[[nm]][2],
                        SAVE_PATH   = SAVE_PATH_DRUG)
}
