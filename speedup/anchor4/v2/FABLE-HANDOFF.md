# Fable’a devir · A4 v2 ve sonraki yama

**Makale için önerilen ana iddia:** A4, belirli girdilerde ilk rastgele tanıktan bir kökü doğrulayıp sonraki tur sayısını azaltabiliyor. Her sabit bileşik için tek yanlı hata sınırı korunuyor. En belirgin kazanç, komşuları belirli bir çarpan yapısına sahip asallarda. Olağan girdilerde genel hız rekoru gösterilmedi.

Bu çalışma tek bir sayının asallık kararını inceliyor. `probable-prime` çıktısındaki güvence, bağımsız ve düzgün rastgele tanıklarla, her sabit bileşiğin yanlış kabul edilme olasılığı içindir. Bir girdinin çıktıdan sonra asal olma olasılığını hesaplamaz. Yalnız kesin karar veren dallar `prime` üretir. Zamanları eşleştirmek için kullanılan sabit tohumlar doğrulama ve ölçüm içindir.

## Koda ne girdi?

- **Başlangıç sürümü** Fable’ın `bf6d95c` commitidir. Yayına alınan C kaynağının SHA-256 değeri `e8cf9aefcda5148dbd491bc631fe081eaa9797d47883d0a9518e5988b1847aa4`. Kod, önceki çalışmalardan geç SQFT3 geçişinde hesabı yeniden kullanmayı, uygun girdilerde mertebeden kesin karar çıkarmayı ve iki özel Gauss dalını da içerir. [Asıl C kaynağı](a4v2.c) · [Deneydeki kaynak kimlikleri](paper-evidence/sources.json)
- **Özel 2/60 sınıfı.** Taranan sınıra göre n−1’in düzgün kısmı tam 2, n+1’inki tam 60 olduğunda ve dalın diğer koşulları sağlandığında, sabit sekizinci ve kübik kök ilk rastgele tanıkla birleştirilir. Asalda beşinci kök edinme olasılığı 4/5’tir. k=128 hedefinde edinim varsa toplam 5, yoksa 7 halka turu çalışır. Beklenti 5,4 turdur. Önceki 6/8 düzeni 142 bitlik sınır veriyordu. Karşılaştırma aynı istenen 128 bit hedefinde yapılmıştır. k=256’da önceki 10/15 düzeni sürer. Ayrı 2/84 örneklerinde sekizinci kök ile tek torus mertebelerini paylaşmak da ölçüldü.
- **Son iki değişiklik.** Önceki `e9d5fc13` sürümüne göre, 3 sayısı n−1’i tam bir kez böldüğünde eksik kübik mertebe ilk skaler tanıktan edinilebiliyor. Beş asal çarpanlı bileşiklerde, tekrarlar dahil, d eski skaler mertebe olmak üzere yönü henüz bilinmeyen turun yanlış kabul olasılığı en çok 1/(3d⁴). Diğer çarpan sayıları ayrı sınırlarla kapsanır. İkinci değişiklik karma halka turunda iki kısa kuvveti ortak bir Öklid zinciriyle hesaplar. Üs çiftlerinin determinantı tam ikidir. Bu zincir aynı iki kalanı üretir. [İspat ayrıntıları](paper-evidence/proof.md)

## Hangi kazanç gösterildi?

2/60 sınıfından ayrı seçilmiş 12 asal, üçer tanık dizisiyle ölçüldü. k=128’de ortalama ağırlıklı modüler iş yeni dalda **14,885**, önceki Gauss yolunda **16,547**, düzeltilmiş A4’te **20,061**, doğrudan SQFT3’te **20,750** oldu. Düzeltilmiş A4’e göre %25,8 azalma var. 36 karşılaştırmanın 33’ünde kazanıldı, üçünde kaybedildi. Aynı deneydeki 12 bileşikte üçer dizinin tamamı eşitti. Bu sınıf 848 girdilik olağan arşivde hiç görülmedi. İş birimi duvar saati değildir. [Özel sınıfın sayımları](paper-evidence/class-2-60.json)

Son skaler kübik değişiklik tek başına, önceki araştırma sürümüne karşı 424 A4-pozitif girdide iki hedefle ölçüldü. k=128’de ortalama ağırlıklı iş %0,080, k=256’da %0,328 azaldı. Toplam 848 kararın 10’unda dal açıldı ve bunlar yedi farklı girdiye aitti. 72 dengeli yarıasalda iki hedefte de iş eşitti. Arşiv A4’ün kabul ettiği adaylardan üretildi. Bu 424 girdinin hepsine bağımsız asallık sertifikası atfetmeyin. İki değişikliğin birlikte ölçüldüğü dört olağan asalın üçer tanık dizisindeki aritmetik kazancı %0,232 ve %0,396 oldu. [Skaler değişikliğin ayrı sayımı](paper-evidence/scalar-work.json) · [Birleşik sürümün aritmetik sayımı](paper-evidence/combined-work.json)

**Olağan girdilerde süre.** Apple M5 Max üzerinde dört sertifikalı 4096-bit asal ve çarpanları doğrulanmış dört dengeli yarıasal kullanıldı. Her girdi ve hedef için üç eşleşmiş ziyaret yapıldı. Her iki arka uç tek iş parçacıklıydı. Aşağıdaki milisaniyeler sekiz girdinin ayrı medyanlarının eşit ağırlıklı ortalamasıdır. 55 zamanlama bloğundan 54’ü önceden belirlenen işlemci yükü ölçütünü geçti. Makineye ve bu küçük panele özgü sıralama aşağıdadır.

| Hedef | Aritmetik | Bu yama | Önceki araştırma sürümü | Fable v2 | Düzeltilmiş A4 | SQFT3 |
|---|---|---:|---:|---:|---:|---:|
| 2⁻¹²⁸ | GMP | 31,264 | 30,631 | **30,052** | 30,529 | 89,185 |
| 2⁻¹²⁸ | SME2 | **21,855** | 22,812 | 22,479 | 22,499 | 73,193 |
| 2⁻²⁵⁶ | GMP | 39,471 | 40,645 | **39,230** | 40,501 | 160,751 |
| 2⁻²⁵⁶ | SME2 | 29,197 | 29,473 | **28,920** | 29,026 | 132,422 |

SME2 ve 2⁻¹²⁸ hücresinde yama Fable v2’den %2,8 daha kısa sürdü. Diğer üç hücrede Fable v2 öndeydi. Dengeli yarıasallar erken elendiği için son iki değişiklik bu dört girdinin modüler işini azaltmadı. Kübik dalın açıldığı, ayrıca seçilmiş tek 4096-bit asalda k=256 SME2 süresi 148,872 ms’den 144,006 ms’ye indi. Bu girdi sekizli ortalamanın dışındadır. [Girdiler](paper-evidence/inputs.json) · [Ham süreler](paper-evidence/visits.jsonl) · [Girdi ve grup medyanları](paper-evidence/timings.json)

## Doğrulama ve literatür

336 küçük modülde C kodunun 871.902 skaler kararı bağımsız GMP üs hesabıyla eşleşti. Eşleşmiş GMP ve fiziksel SME2 koşularının 270 arka uç karşılaştırmasında tanıklar, karar planı ve rastgele üretecin son durumu aynıydı. Birleşik kaynak temiz başlangıç commitine uygulandı. Genel öz sınama, AddressSanitizer ve UndefinedBehaviorSanitizer denetimleri geçti. Neon xhigh ve Fable 5.2, kübik ispatı önceki A4 lemmaları altında inceledi. Bunlar model incelemeleridir. Makale için bağımsız insan hakemliği ayrıca gerekir. [Tam sayım](paper-evidence/counts.json) · [Arka uç karşılaştırması](paper-evidence/parity.json) · [Derleme ve denetimler](paper-evidence/distribution.json)

Doğrulanmış birim kökün ürettiği altgrubu kullanan mertebe testi Berrizbeitia–Berry (2000) ve Damgård–Frandsen (2006, §3.1) temelindedir. Sekizinci kök, negatif normlu örnekleme ve rastgele turda kök öğrenme için Seysen’in SQFT3 çalışması da öncüldür. Skaler kübik koşul, genelleştirilmiş güçlü q-testleriyle akrabadır. Yayında incelenmeye değer katkı belirli koşullarda bu kontrollerin birleşimi, dallara göre hata hesabı ve ölçülen maliyetidir. Genel yöntem önceliği, daha güçlü kriptografi veya bütün işlemcilerde hız üstünlüğü bu verilerden çıkmaz. [Berrizbeitia–Berry](https://doi.org/10.1006/jsco.1999.0343) · [Damgård–Frandsen](https://www.brics.dk/RS/03/9/BRICS-RS-03-9.pdf) · [Seysen](https://eprint.iacr.org/2005/462) · [Castillo vd.](https://arxiv.org/abs/1412.5226)
