C     FLUKA 4 allocates its blank common in FLMALC, which BeAGLE calls
C     before NCDTRD. FLUKA 2011 has no such routine: nothing to do.
      SUBROUTINE FLMALC
      RETURN
      END
