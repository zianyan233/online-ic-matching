# Local correspondence draft

**To** Arghya Chakraborty and Varun Gupta

**Subject** A finite-market separation for the balanced question in arXiv:2612.05194v1

Dear Arghya and Varun,

Your December preprint asks whether ordinary arrival-time IC permits a better guarantee on balanced complete markets than position-server fairness. I found a separation with just three users and three servers. With optional matching, an ordinary-IC policy guarantees 14/31 for every nonnegative weight matrix, above your sharp PSF value of 4/9. Requiring full use gives equality at 4/9. With four users and four servers the separation survives full use, with a guarantee of 68/177 against 3/8. Optional use gives 477/1178 against 2/5.

The construction mixes a policy based on the relative ranks of row favorites with your scaled transportation policy. The first transportation step picks a uniform edge, and the last step does so too when the total number of servers equals the number of users. Accounting for the weight outside an offline optimum at these steps pays for the edges discarded by the favorite policy. The three-user full-use upper bound allows algorithms to use the actual values.

I also give a PSF policy attaining 1/n for arbitrary revealed neighborhoods, and a star/single-edge proof of the matching upper bound for every rectangular size when isolated users are allowed. The manuscript credits the balanced impossibility to Theorem 4.1 of your September preprint.

I would welcome your thoughts on the three-user upper bound and on whether the improvement can persist uniformly over balanced sizes. I have a manuscript and exact certificates available if you would like to examine them.

Best regards,

Yuanhongde Wang

[ORCID 0009-0002-0915-1481](https://orcid.org/0009-0002-0915-1481)
