      SUBROUTINE MYCOLORS (COLORS)
*     ===================
      USE MSFLIB
      INTEGER*4 IDUMMY4
      INTEGER*4 COLORS(0:15)
*      DATA  COLORS/#00 00 00, #7F 00 00, #00 7F 00, #7F 7F 00,     ! 0 - 3
*     1             #00 00 7F, #7F 00 7F, #00 7F 7F, #7F 7F 7F,     ! 4 - 7 
*     2             #00 37 37, #FF 00 00, #00 FF 00, #FF FF 00,     ! 8 - 11
*     3             #00 00 FF, #FF 00 FF, #00 FF FF, #FF FF FF/     !12 - 15
      
      IDUMMY4 = remapallpalettergb (COLORS)

*     IDUMMY4 = remappalettergb (COLORS(0), #00 00 00)    ! $BLACK		
*     IDUMMY4 = remappalettergb (1, #7F 00 00)    ! $BLUE
*     IDUMMY4 = remappalettergb (2, #00 7F 00)    ! $GREEN
*     IDUMMY4 = remappalettergb (3, #7F 7F 00)    ! $CYAN
*     IDUMMY4 = remappalettergb (4, #00 00 7F)    ! $RED
*     IDUMMY4 = remappalettergb (5, #7F 00 7F)    ! $MAGENTA
*     IDUMMY4 = remappalettergb (6, #00 7F 7F)    ! $BROWN
*     IDUMMY4 = remappalettergb (7, #7F 7F 7F)    ! $WHITE (LIGHTGRAY)
*     IDUMMY4 = remappalettergb (8, #3F 3F 3F)    ! $GRAY
*     IDUMMY4 = remappalettergb (9, #FF 00 00)    ! $LIGHTBLUE
*     IDUMMY4 = remappalettergb (10,#00 FF 00)    ! $LIGHTGREEN
*     IDUMMY4 = remappalettergb (11,#FF FF 00)    ! $LIGHTCYAN
*     IDUMMY4 = remappalettergb (12,#00 00 FF)    ! $LIGHTRED
*     IDUMMY4 = remappalettergb (13,#FF 00 FF)    ! $LIGHTMAGENTA
*     IDUMMY4 = remappalettergb (14,#00 FF FF)    ! $YELLOW
*     IDUMMY4 = remappalettergb (15,#FF FF FF)    ! white
      RETURN
      END
