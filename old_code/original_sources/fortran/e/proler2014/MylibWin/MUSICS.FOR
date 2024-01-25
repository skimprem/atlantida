      SUBROUTINE MUSKAPIT ()
*     ===================
      USE MSFLIB
      call beepqq (330,200)        ! E-mi
      call sleepqq (150)
      call beepqq (349,150)        ! F-fa
      call sleepqq (150)
      call beepqq (392,100)        ! G-sol
      call sleepqq (150)
      call beepqq (262,200)        ! C-do
      call sleepqq (150)
      call beepqq (262,200)        ! C-do
      call sleepqq (150)
      call beepqq (262,200)        ! C-do
      call sleepqq (150)
      call beepqq (262,300)        ! C-do
      call sleepqq (150)
      RETURN
      END

      SUBROUTINE MUSVOLNA ()
*     ===================
      USE MSFLIB
      call beepqq (587,200)          ! D=re (upper)
      call sleepqq (100)
      call beepqq (523,100)          ! C=do (upper)
      call sleepqq (100)
      call beepqq (587,100)          ! D=re (upper)
      call sleepqq (500)
      call beepqq (294,200)          ! D-re
      call sleepqq (100)
      call beepqq (294,100)          ! D-re
      call sleepqq (100)
      call beepqq (392,100)          ! G-sol
      call sleepqq (900)
      RETURN
      END

      SUBROUTINE MUSVARAG ()
*     ===================
      USE MSFLIB
      call beepqq (440,400)          ! A-la
      call sleepqq (100)
      call beepqq (440,300)          ! A-la
      call sleepqq (200)
      call beepqq (494,200)          ! B-si
      call sleepqq (200)
      call beepqq (523,300)          ! C-do (upper)
      call sleepqq (100)
      call beepqq (523,400)          ! C-do (upper)
      call sleepqq (300)
      call beepqq (588,200)          ! D-re
      call sleepqq (200)
      call beepqq (660,400)          ! E-mi
      call sleepqq (100)
*     call beepqq (392,100)          ! G-sol
*     call sleepqq (100)
      call beepqq (440,400)          ! A-la
      call sleepqq (100)
      RETURN
      END
