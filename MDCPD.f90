!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!       The MD-CPD chart for monitoring one                          !
!       sequential process                                           !
!       Output: RL, the run length                                   !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
subroutine md_cpd(xx, nn, pp, mu, cov, hn, RL)
implicit none
integer, intent(in)              :: nn, pp
double precision, intent(out)    :: RL
double precision, intent(in)     :: xx(nn,pp), mu(pp), cov(pp,pp), hn(nn)
integer                          :: jj, tau, flag, ll
double precision                 :: QQ(nn,pp), SS(nn,pp), sig(pp,pp)
double precision                 :: AA(pp), BB(nn), VV(nn), Cns(nn), Cn
double precision                 :: sum1
sig = inv(cov,pp)
flag = 0
jj = 0
Cn = 0d0
SS = 0d0
QQ = 0d0
do while(flag==0 .and. jj < nn)
    jj = jj + 1
    if (jj == 1) then
        SS(jj,:) = (xx(jj,:) - mu)
        QQ(jj,:) = jj * (xx(jj,:) - mu)
    else
        SS(jj,:) = SS(jj-1,:) + (xx(jj,:) - mu)
        QQ(jj,:) = QQ(jj-1,:) + jj * (xx(jj,:) - mu)
    end if
    BB(jj) = dble(jj * (jj + 1)) / 2d0
    VV(jj) = dble(jj * (jj + 1) * (2*jj + 1)) / 6d0
    do tau = 0, jj - 1
        if (tau == 0) then
            AA = QQ(jj,:) - tau * SS(jj,:)
        else
            AA = QQ(jj,:) - QQ(tau,:) - tau * (SS(jj,:) - SS(tau,:))
        end if
	    Cns(tau+1) = 0d0
        do ll = 1, pp 
            Cns(tau+1) = Cns(tau+1) + AA(ll)**2 / ( VV(jj-tau) * cov(ll,ll) )	
        end do 
    end do
    Cn = maxval(Cns(1:jj))
    if(Cn>hn(jj)) flag = 1
end do
RL = dble(jj)
end subroutine md_cpd