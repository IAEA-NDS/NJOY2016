# 15. MODER

MODER converts the new ERRORR tapes between ASCII and binary form in both directions: MF34 sections with several blocks (MT291–298), MF3 MT291–298 with one list per order, and the ERRORR MF40 tapes. Its input is that of NJOY2016.

**Directory of MF1.** The number of directory cards (NXC of MF1/MT451) is counted on the tape. When the file gives another number it is corrected on the output tape, with a message; NJOY2016 copies NXC cards, and with a number that is too large the next section is lost, without a message in some files. If the text does not have the NWD cards that the file gives, MODER stops with an error that says it. Tapes with the right number do not change.
