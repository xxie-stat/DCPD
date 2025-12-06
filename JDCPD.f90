!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!       The JD-CPD chart for monitoring one                          !
!       sequential process                                           !  
!       Output: RL, the run length                                   !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
subroutine jd_cpd(xx, nn, pp, mu, cov, hn, RL)
implicit none
integer, intent(in)              :: nn, pp
double precision, intent(out)    :: RL
double precision, intent(in)     :: xx(nn,pp), mu(pp), cov(pp,pp), hn(nn)
integer                          :: jj, ll, tau, flag
double precision                 :: QQ(nn,pp), HH(nn,pp), KK(nn,pp), SS(nn,pp)
double precision                 :: RR(pp), BB(nn), DD(nn), VV(nn), Cns(nn), Cn, temp

flag = 0
jj = 0
Cn = 0d0
HH = 0d0
QQ = 0d0
KK = 0d0
SS = 0d0
do while(flag==0 .and. jj < nn)
    jj = jj + 1
    if (jj == 1) then
        HH(jj,:) = (xx(jj,:) - mu)**2
        QQ(jj,:) = jj * (xx(jj,:) - mu)**2
        KK(jj,:) = (xx(jj,:) - mu)
        SS(jj,:) = jj * (xx(jj,:) - mu)
    else
        HH(jj,:) = HH(jj-1,:) + (xx(jj,:) - mu)**2
        QQ(jj,:) = QQ(jj-1,:) + jj * (xx(jj,:) - mu)**2
        KK(jj,:) = KK(jj-1,:) + (xx(jj,:) - mu)
        SS(jj,:) = SS(jj-1,:) + jj * (xx(jj,:) - mu)
    end if
    BB(jj) = dble(jj * (jj + 1)) / 2d0
    VV(jj) = dble(jj * (jj + 1) * (2*jj + 1)) / 6d0
    do tau = 0, jj - 1
        if (tau == 0) then
            RR = QQ(jj,:) - tau * HH(jj,:)
            DD = SS(jj,:) - tau * KK(jj,:)
        else
            RR = QQ(jj,:) - QQ(tau,:) - tau * (HH(jj,:) - HH(tau,:))
            DD = SS(jj,:) - SS(tau,:) - tau * (KK(jj,:) - KK(tau,:))
        end if
        Cns(tau+1) = 0d0
        do ll = 1, pp 
            Cns(tau+1) = Cns(tau+1) + (RR(ll) - BB(jj-tau) * cov(ll,ll))**2  &
					/ (2d0 * VV(jj-tau) * cov(ll,ll)**2)   &
					+ DD(ll)**2 / (VV(jj-tau) * cov(ll,ll))	
        end do 
    end do
    Cn = maxval(Cns(1:jj))
    if(Cn>hn(jj)) flag = 1
end do
RL = dble(jj)
end subroutine jd_cpd