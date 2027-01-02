//! The styles that come with the crate: some that sound like languages of Earth, by the sounds
//! those have and how they put them together, and some for peoples Earth never had. Their words
//! are made up; the endings of places are the languages' own.

/// How many of the last are for peoples Earth never had.
pub const NOBODYS: usize = 4;
/// Each in the text a [`crate::Style`] reads. The first is the plain one, for whatever no people named.
pub const THEMES: [&str; 34] = [
    "name plain
     starts k t v s r m n l d th z b h sh g p; joins k t v s r m n l d th z b h sh g p
     vowels a e i o u ae ai or; ends -; syllables 2 3",
    "name hawaiian
     starts k*4 h*3 m*3 l*3 p*3 n*2 w*2 -*3; joins l*3 k*3 n*3 m*2 h*2 p*2 w '*2
     vowels a*6 o*3 i*3 u*3 e*2 ai ao au ei; ends -; syllables 2*3 3*4 4
     harbour hana-*2 hono-*2; river wai-; mine mauna-*2 pu'u-; town hale- ka-*2 lahai-
     shifts k>t l>r w>v h>f '>k; spelling wu>u",
    "name norse
     starts h*2 b br d dr f fr g gr k*2 l n r s sk*2 st t th*2 tr v*2 hj bj -*2
     joins r*2 l*2 n*2 g d v rn rd ld lf nd ng sk st gg kk rg lm; vowels a*4 o*2 e*2 i*2 u ei au y
     ends r*3 n*2 l rn nd ld k g m d; syllables 1*3 2*3
     harbour -vik*4 -havn*3 -fjord*2 -nes; river -os*2 -elv*2; mine -berg*2 -fjell
     town -by*3 -stad*3 -heim*3 -borg*2 -gard -dal; people -ir*2 -ing
     shifts au>o ei>e k>g p>b t>d th>t",
    "name saxon
     starts b br c ch cl d f g gr h*2 l m n p r s sh st str sw t th w*2 wh -; joins r l n d t ck ll rn rd mb nd st ld dd
     vowels a*3 e*3 i*2 o*2 u ea ee oo; ends n*2 r*2 d t l ck rn ll m s; syllables 1*4 2*2
     harbour -mouth*3 -port*2 -wick*2 -haven; river -ford*4 -bridge*3 -bourne -well; mine -ridge -cliff -hill -den
     town -ton*4 -ham*4 -bury*3 -ley*2 -stead -worth; people -ing*2 -ish; shifts c>k ch>k sh>sk w>v wh>w ee>e oo>o",
    "name german
     starts b*2 br d f fr g gr h*3 k kr l m n r s sch*2 st str t w*3 z pf; joins r l n d b g ss tt ll rn nd lz mm ng ch rg
     vowels a*3 e*3 i*2 o*2 u ei*2 au ie; ends n*2 r*2 l rn ld rt ss ch nd s; syllables 1*4 2*2
     harbour -hafen*3 -munde*2; river -furt*3 -bach*3 -bruck*2; mine -berg*3 -stein*2 -fels
     town -burg*3 -dorf*2 -heim*2 -stadt -hausen*2 -ingen*2; people -en -er; shifts pf>p sch>s z>t ch>k ss>t ei>i au>u",
    "name welsh
     starts c*2 g*2 gw*2 ll*3 p pr t tr d dr b br m*2 n rh*2 h cr; joins r l n dd*2 nt rn ll th ff ch g f nn rth
     vowels a*3 e*3 i*2 o*2 y*3 ae au wy; ends n*3 dd*2 r th l d ch nt g s; syllables 1 2*4 3
     harbour aber-*3 porth-*2; river pont-*2 rhyd-; mine bryn-*2 moel- pen-; town llan-*4 caer-*2 tre-*2 din-
     people -og -ydd; shifts dd>th ll>l rh>r ff>f y>e wy>oe gw>gu",
    "name gaelic
     starts b c*3 d*2 dr f fl g gl m*2 n r s t tr l cr -; joins r l n nn*2 ll rr bh dh gh ch*2 rg sc mh g d
     vowels a*3 ea*2 ai o*2 oi i*2 ie u e eo; ends n*3 gh*2 ch*2 r l nn d rt s; syllables 1*2 2*4
     harbour inver-*3 port-*2; river ath-*2 inver-; mine slieve- ben-*2 knock-*2; town bally-*3 kil-*3 dun-*3 ard-
     people -ach*2 -an; shifts bh>v mh>v dh>gh c>k ea>a eo>o",
    "name latin
     starts b c*3 f fl g l*2 m*2 n p*2 pr r s*2 st t*2 tr v*2 qu -*3; joins r*2 l*2 n*2 t c d v s b m nt st rn lb mn nd ct ll rr nc
     vowels a*4 e*3 i*3 o*2 u*2 ae au; ends a*4 us*3 um*2 o*2 ia*2 is; syllables 2*3 3*3
     harbour -ostia*2 -ora; river -ona*2 -avia; mine -aria*2 -ura; town -um*2 -ium*2 -ia*3 -entia -anum*2; people -i -ones -ini
     shifts us>o um>o ae>e au>o qu>c ct>tt",
    "name greek
     starts k*3 th*2 m*2 p*3 l*2 d*2 ph*2 t s*2 kh pr tr kl kr g n r h x -*3; joins r*2 l*2 n*2 k m t th s d g p mph nth rk ss str ll kr ndr rg
     vowels a*4 e*3 i*2 o*3 y ai eu oi; ends os*4 a*3 on*3 ia*3 is*2 e*2 es; syllables 2*4 3*3
     harbour -ormos*2 -akte; river -potamos*2 -rhoe; mine -oros*2 -petra; town -polis*5 -ia*2 -ussa; people -oi*2 -ones
     shifts ph>f kh>h th>t y>i ai>e oi>i eu>ev",
    "name french
     starts b*2 br ch*2 cl d f fl g gr j l*2 m*3 n p*2 pr r s*2 t tr v*2 -*2; joins r l n m v ss ll rn nt rd nn tt ch g mb nc
     vowels a*3 e*3 i*2 o*2 ou*2 ai au u oi; ends n*2 s*2 lle*2 t*2 r rre nt gne c x; syllables 1 2*4 3
     harbour port-*2 -mer; river pont-*3 -eau; mine mont-*3 roche-*2; town -ville*4 -court*2 -ac*2 -igny*2; people -ois -ais
     shifts ch>c ou>o oi>e lle>la gne>nha au>a eau>el",
    "name spanish
     starts b c*3 d f g h l m*2 n p*2 r s*2 t tr v*2 z j -*3; joins r*2 l*2 n*2 d*2 v b m z ll*2 rr nt nd ld rc mb st c g j
     vowels a*6 e*3 o*4 i*2 u ue ie; ends -*4 n*2 s*2 r z l; syllables 2*3 3*4
     harbour cala_- -mar*2 puerto_-*2; river guadal-*2 puente_-; mine monte_- cerro_-; town villa-*2 casa- -illo -ona -ejo; people -os*2 -eses
     shifts ll>lh j>x ie>e ue>o z>c",
    "name slavic
     starts b*2 br bl v*3 d dr g gr k*2 kr l m n*2 p*2 pr r s*2 st sl z*2 zl t tr ch zh y; joins r l*2 n*2 d v*2 z m sk st rn ln dn rv k ch zh t vl
     vowels a*3 o*4 e*3 i*2 u; ends v n*2 k r l d zh ts; syllables 1*2 2*4
     harbour -morsk*3 pri-; river -brod*3 ust-*2; mine -gora*2 -gorsk*3; town -grad*3 -gorod*2 -ov*3 -ovo*3 -itsa*2 -ets; people -ane*2 -yaki
     shifts g>h zh>z ch>ts v>w y>i",
    "name finnish
     starts k*4 h*2 l*2 m*2 n p*3 r*2 s*3 t*3 v*2 j*2 -*3; joins l*2 n*2 r k t v s m j kk ll nn tt lk nt rv sk rt mm ks
     vowels a*4 e*2 i*3 o*3 u*2 aa*2 ii uo ie ai y; ends -*6 n s; syllables 2*5 3
     harbour -lahti*4 -ranta*3 -niemi*2; river -joki*4 -koski*2; mine -vaara*2 -maki*2 -vuori; town -la*3 -kyla*2 -linna*2; people -laiset
     shifts uo>oo ie>ee k>g t>d p>b",
    "name turkic
     starts k*3 b*2 d*2 t*2 s*2 y*2 g ch*2 m -*3; joins r l n k z y sh m lt rk rd nd t kt ld b
     vowels a*5 e*3 i*3 u*2 o*2; ends n*2 r*2 k*2 sh*2 m l z; syllables 1*2 2*5 3
     harbour -liman*3 -yali; river -su*3 -chay*2; mine -dagh*3 -tepe*2 -tash; town -abad*2 -kent*3 -hisar*2 -shehir*2 -kale; people -lar*2 -li
     shifts y>j sh>s ch>sh g>h",
    "name mongol
     starts b*2 kh*4 d*2 t*2 s g*2 m n z ts j -*3; joins r*2 l*2 g*2 n rg lg kh gd d b lkh nd mb
     vowels a*4 e*2 u*3 o*2 uu aa oo i; ends n*3 r*2 l*2 g*2 d kh; syllables 1 2*5 3*2
     harbour -nuur; river -gol*3 -muren; mine -uul*3 -tolgoi; town -khot*3 -balgas -ord; people -ud*3 -chin
     shifts kh>k ts>ch uu>u aa>a oo>o",
    "name arabic
     starts b*2 d f h*3 j k*2 kh*2 m*3 n*2 q*2 r*2 s*2 sh*2 t w y z -; joins r l m n b d f h*2 q s sh z y w bb dd rr ss mm hr sk rb jd
     vowels a*6 i*3 u*2; ends r*2 d*2 b m n*2 h*2 l f s t q iya*2 a; syllables 2*5 3*2
     harbour mina_-*2 ras_-*2; river wadi_-*3 ain_-*2; mine jabal_-*2 tel_-; town beit_-*2 qasr_- dar_- al_-*2; people beni_-*2 -i*2
     shifts q>g j>zh w>v kh>h",
    "name persian
     starts b d*2 f g h k*2 kh*2 m*2 n p*2 r s*2 sh*3 t z*2 j gh -*2; joins r l n m z sh rd nd st rz v b hr sht d rm f kh
     vowels a*6 i*3 u*2 o*2 e*2; ends n*3 r*2 z*2 d sh m k; syllables 1*2 2*5
     harbour bandar_-; river -rud*3 -ab*2; mine -kuh; town -abad*4 -shahr*2 -gerd*2 -an; people -ian*2 -an
     shifts kh>h sh>s v>w gh>g",
    "name akkadian
     starts b*2 d g h k*2 l m*2 n*2 r s sh*3 t z -*4; joins r l sh*2 b d k m n pp rr sht bb ll kk bt rg nd
     vowels a*5 i*3 u*4 e; ends r*2 m*2 k*2 sh l u*2; syllables 2*5 3*2
     harbour kar_-; river nar_-; mine -shadu*2; town dur_-*2 bit_-*2 bab-; people -u; shifts sh>s k>kh p>f",
    "name indic
     starts b bh*2 ch d dh g gh h j k*3 m*2 n p*3 pr r s*2 sh t v*2 y kr -*3; joins r*2 l n*2 d t v*2 j sh m nd shn ndr kt ksh tr dh rm y mb st
     vowels a*6 i*2 u*2 e o; ends a*5 i*2 u; syllables 2*3 3*4
     harbour -pattana*2 -patnam; river -nadi*2 -ghat*2; mine -giri*3 -shila; town -pura*4 -pur*3 -nagar*3 -garh*2; people -iya -as
     shifts v>b sh>s ksh>kh y>j a>o",
    "name tamil
     starts k*3 m*2 p*3 t*2 v*3 n s*2 -*3; joins l*2 r n*2 y v d nd tt*2 mb nk ll rr kk nj zh m
     vowels a*5 i*2 u*3 e o ai; ends m*2 n*2 r l i*2 u*2 ai*2; syllables 2*2 3*4
     harbour -pattinam*2 -turai*2; river -aru; mine -malai; town -ur*4 -puram*3 -kudi*2; people -ar; shifts p>h v>b zh>l ai>e",
    "name chinese
     starts b ch d f g h*2 j*2 l*2 m n p q s sh*2 t w x*2 y*2 z zh*2; joins b d g h j l m n sh t w x y zh nj ngzh nd ngsh nsh ngl ngd nx ngh
     vowels a*4 i*2 u*2 e ai ei ao*2 ou uo ia; ends n*3 ng*4 -*3; syllables 1 2*6
     harbour -gang*2 -hai -wan; river -he*2 -jiang*3 -chuan; mine -shan; town -zhou*4 -yang*2 -cheng*2 -an; shifts zh>j x>s sh>s ch>ts",
    "name japanese
     starts k*4 s*3 t*2 n*2 h*2 m*3 y*2 r w g b -*3; joins k*3 s*2 t*2 n*2 m*3 r*3 g*2 w z d b nd mb y
     vowels a*5 i*3 u*2 o*4 e*2; ends -*9 n; syllables 2*4 3*4
     harbour -hama*3 -ura*2 -tsu*2 -minato; river -kawa; mine -yama*4 -mine; town -moto*2 -shiro*2 -hara*2 -saka
     shifts e>i o>u h>f k>g; spelling si>shi ti>chi tu>tsu hu>fu yi>i ye>e wu>u wo>o we>e wi>i zi>ji di>ji du>zu",
    "name korean
     starts k g*2 n d*2 m*2 b s*3 j*2 ch h*2 p -*2; joins n m r ng nd nj ngs ns mj lg kd ks
     vowels a*3 eo*3 o*2 u*2 i*2 ae eu yeo; ends n*4 ng*4 l*2 k m p; syllables 1 2*6
     harbour -po*3 -hang; river -gang*2 -cheon*3; mine -san*4 -bong; town -ju*4 -seong*2 -ri; shifts eo>o eu>u ch>j g>k",
    "name malay
     starts b*3 d g j k*2 l m*2 n p*3 r s*3 t*2 -*2; joins l r*2 n m b d t k ng nd mb nt ngg mp nj rt y w
     vowels a*6 e*2 i*2 u*3 o; ends n*2 ng*4 r*2 t k s h l m -*3; syllables 2*5 3*2
     harbour tanjung_-*2 teluk_-*2; river kuala_-*3 muara_-*2; mine gunung_- bukit_-*3; town kota_-*2 kampung_-*2; shifts e>a j>d r>l w>v",
    "name swahili
     starts m*3 b d k*3 l n ng t*2 s z w*2 mb*2 nd nj ny ch sh v -*2; joins l*2 r*2 n m b k*2 z d mb*2 nd*2 ng*2 ngw sh w t y
     vowels a*6 i*3 u*3 e*2 o*2; ends -; syllables 2*3 3*4
     harbour bandari_- -ni; river mto_-; mine kilima_-*2; town -ni*3 ki-*3 ma-; people wa-*4 ba-; shifts l>r b>v k>g sh>s z>dz",
    "name yoruba
     starts b*2 d f g gb*2 j k l*2 m n r s*2 sh t w y -*5; joins b d*2 gb*2 j k*2 l*2 r*2 sh*2 s t*2 w n m f
     vowels a*4 e*3 i*3 o*4 u; ends -*6 n*2; syllables 2*3 3*4
     harbour eko-; river odo-*2 -odo; mine oke-; town ile-*3 ilu- igbo-; shifts gb>b sh>s j>y r>l",
    "name nahuatl
     starts t*3 tl*2 ch*2 x*2 c*3 m*2 n ts hu*2 p y z cu -*4; joins c*2 l*2 tl*2 p t*2 x ch m n z hu ll tz ht zt
     vowels a*4 e*2 i*3 o*2; ends tl*2 li*2 tli*2 c*2 n -*3; syllables 2*3 3*3
     harbour -apan; river -atl -apan*2; mine -tepec; town -tlan*4 -titlan*2 -co*3 -calco -tenco; people -tec; shifts tl>t hu>gu x>j tz>s",
    "name maya
     starts b ch*2 k*2 p t tz*2 x*2 h y*2 m*2 n l -*2; joins l k*2 n b*2 x m t lk kch kb y j
     vowels a*4 i*2 u*3 e*2 o*2; ends l*3 n*2 b k*3 m x tz; syllables 1*2 2*5
     harbour -polol -nab; river -ha*3; mine -witz; town -tun*3 -mul -kal*2 chi-*2; people -ob; shifts k>ch x>sh tz>ts y>j",
    "name quechua
     starts c*3 ch*3 h*2 ll*2 m*2 p*4 q*3 s t*2 w*2 y*2 -*3; joins ll*2 nt nc mp s*2 r*2 y ch*2 q c sc st rk nq p t lc
     vowels a*6 i*3 u*4; ends -*4 y*2 s q n r; syllables 2*4 3*2
     harbour -cocha; river -mayu*4 -yacu; mine -orco; town -marca*3 -bamba*4 -llacta*2 -tambo*2; people -kuna; shifts q>k ll>y c>k p>f",
    "name inuit
     starts k*2 q*4 n*2 p*2 t*2 s m -*6; joins l*2 r q*2 qq t tt k kk v*2 n nn ng j s m gl rm ll
     vowels a*6 i*5 u*5 aa ii uu; ends t*2 q*4 k*3 -*3; syllables 2*2 3*4
     harbour -vik; river -kuuk; mine -qqaq; town -vik*2 -siaq*2 -soq; people -miut; shifts s>h tt>ts j>y v>b",
    "name silvan
     starts l*3 n*2 m*2 th*2 s*2 f c g r*2 v*2 -*5; joins l*3 r*2 n*3 nd*2 th*2 ll*2 lm ndr v*2 m s rw lth
     vowels a*4 e*4 i*4 o*2 ae*2 ia ie ea u; ends n*4 l*3 r*3 th*2 s -*3; syllables 2*4 3*3
     harbour -vael*2 -faire; river -rill*2 -liss; mine -tarn*2 -kerrin; town -anel*2 -ora*2 -essin; people -ani*2 -eli; shifts th>s ae>e ll>l v>f",
    "name delver
     starts b*2 br d*3 dr g*2 gr k*3 kr th*3 t m n r h; joins r*2 rr rg rd zg nd ld rk dd gg mm rn l
     vowels a*3 o*3 u*4 i*2; ends m*3 n*2 r*2 k*2 d g rn rk ld; syllables 1*2 2*4
     harbour -grund; river -drenn; mine -delv*2 -garn; town -hold*3 -keld*2 -burr; people -ar -uk; shifts th>d k>g u>o b>p",
    "name harsh
     starts gr*3 g*2 k*2 kr*2 z*2 sk sn shr b dr gh*2 v r -; joins zg*2 rg*2 gg kk gd rz g k shk zd gr nk
     vowels a*3 u*4 o*2 i; ends k*3 g*3 zg sh*2 z rk gh t; syllables 1*2 2*4
     harbour -kosh; river -vur; mine -grod*2 -krag; town -gash*2 -muk*2 -brakh; people -ai -uk; shifts g>k z>s sh>k u>o",
    "name hissing
     starts s*4 ss sh z x h v th n -; joins ss*2 s*2 sh th z x ls rs hs v l n
     vowels i*4 a*3 e*2 y*2 ia ui; ends s*3 ss*2 th x sh l -*2; syllables 1 2*5 3*2
     harbour -yss; river -isha*2 -sel; mine -xith; town -issa*3 -eth*2 -ush; people -iss; shifts s>z th>s i>e x>sh",
];
