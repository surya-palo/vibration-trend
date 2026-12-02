# Vibration Trend Classifier

![competition](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)
![rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/surya-palo/vibration-trend/rank.svg)
![reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/surya-palo/vibration-trend/reward.svg)

Entry for the [Vibration Trend Classification and Onset Estimation](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08) bounty on make.fun.

`main.py` (Python 3.13, standard library only) reads a vibration series, separates active readings from inactive floor readings, applies the insufficient-data rules, then classifies the baseline trend (sustained rise, step, spike recovery, or no change) and estimates the onset time. It passes all 8 public examples of the kit.
