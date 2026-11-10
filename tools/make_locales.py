"""Writes jilfema/locales/*.json from the tables below (the built-in translations of JILFEMA's menus, buttons and
page titles). Run: python tools/make_locales.py. Translators can instead edit the JSON files directly, or use
❓ Help → 🌐 Translations in the app; texts not listed stay in English."""

import json
import os
import re

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "jilfema", "locales")

PAGES = ["🏠 Data", "📊 Descriptive statistics", "🧪 Hypothesis tests", "📈 Correlation & regression",
         "📏 Calibration & validation", "🧭 Design of experiments", "🔬 Multivariate (PCA, HCA, PLS)",
         "⏱️ Kinetics & degradation", "💧 Water quality", "🐟 Ecotoxicology", "🧬 MS identification",
         "🌳 Sequences & phylogeny", "✅ QC control charts", "🗺️ Spatial analysis", "🎨 Chart builder",
         "🧮 Mixed models & GLMs", "📐 Power & sample size", "🧰 Templates & batch", "📄 Report", "❓ Help"]
UI = ["Data", "🌐 Language", "Load CSV / Excel", "…or load an example", "Load example", "💼 Project (save / open)",
      "Project name", "💾 Prepare the project file", "Open a project", "📂 Open the project",
      "Autosave to this computer", "Plot settings", "Plot style", "Export format (camera icon)", "Export size",
      "Export resolution (scale)", "❓ How to use this page", "Download table (CSV)", "Download Excel",
      "➕ Add table to report", "➕ Add chart to report", "✏️ Edit chart", "Title", "X-axis title", "Y-axis title",
      "Log x-axis", "Log y-axis", "Grid lines", "Font size", "Height (px)", "Legend", "↩️ Reset", "🧠 Explain",
      "Apply edits", "Download data (CSV)", "Column types",
      "Load a data file or choose an example dataset in the sidebar first."]
TITLES = ["Calibration & method validation", "Design of experiments (DoE)", "Multivariate analysis (chemometrics)",
          "Water quality — nutrients, organic load and anions",
          "Ecotoxicology — effect concentrations, PNEC, risk and EQS", "Quality control charts",
          "🗺️ Spatial analysis (maps, hot spots, interpolation)", "❓ Help — how to use JILFEMA"]
HELP = ["What would you like to do?", "💬 Chat & suggestions (offline assistant)", "📚 Browse the help & demo charts",
        "🔎 Quick search", "❔ Questions & what to try", "🧹 Clear the chat", "Remember my questions on this computer",
        "What can I do with my data?"]
REPORT = ["Report title", "Author", "Date", "Add section", "Heading", "Text"]
ENGLISH = PAGES + UI + TITLES + HELP + REPORT
# page titles that are the page names without their emoji
SAME_AS_PAGE = {"Descriptive statistics": 1, "Hypothesis tests": 2, "Correlation & regression": 3,
                "Kinetics & degradation": 7, "MS identification": 10, "Sequences & phylogeny": 11,
                "Chart builder": 14, "Mixed models & GLMs": 15, "Power & sample size": 16, "Templates & batch": 17,
                "Report": 18}

T = {}
T["es"] = ("Español", "Spanish", """Datos
Estadística descriptiva
Pruebas de hipótesis
Correlación y regresión
Calibración y validación
Diseño de experimentos
Multivariante (PCA, HCA, PLS)
Cinética y degradación
Calidad del agua
Ecotoxicología
Identificación por EM
Secuencias y filogenia
Gráficos de control de calidad
Análisis espacial
Generador de gráficos
Modelos mixtos y GLM
Potencia y tamaño de muestra
Plantillas y lotes
Informe
Ayuda
Datos
Idioma
Cargar CSV / Excel
o cargar un ejemplo
Cargar ejemplo
Proyecto (guardar / abrir)
Nombre del proyecto
Preparar el archivo del proyecto
Abrir un proyecto
Abrir el proyecto
Guardado automático en este equipo
Ajustes de gráficos
Estilo de gráfico
Formato de exportación (icono de cámara)
Tamaño de exportación
Resolución de exportación (escala)
Cómo usar esta página
Descargar tabla (CSV)
Descargar Excel
Añadir tabla al informe
Añadir gráfico al informe
Editar gráfico
Título
Título del eje X
Título del eje Y
Eje X logarítmico
Eje Y logarítmico
Líneas de cuadrícula
Tamaño de letra
Altura (px)
Leyenda
Restablecer
Explicar
Aplicar cambios
Descargar datos (CSV)
Tipos de columna
Primero cargue un archivo de datos o elija un ejemplo en la barra lateral.
Calibración y validación de métodos
Diseño de experimentos (DoE)
Análisis multivariante (quimiometría)
Calidad del agua — nutrientes, carga orgánica y aniones
Ecotoxicología — concentraciones de efecto, PNEC, riesgo y NCA
Gráficos de control de calidad
Análisis espacial (mapas, puntos calientes, interpolación)
Ayuda — cómo usar JILFEMA
¿Qué le gustaría hacer?
Chat y sugerencias (asistente sin conexión)
Explorar la ayuda y gráficos de demostración
Búsqueda rápida
Preguntas y qué probar
Borrar el chat
Recordar mis preguntas en este equipo
¿Qué puedo hacer con mis datos?
Título del informe
Autor
Fecha
Añadir sección
Encabezado
Texto""")
T["fr"] = ("Français", "French", """Données
Statistiques descriptives
Tests d'hypothèses
Corrélation et régression
Étalonnage et validation
Plans d'expériences
Multivarié (ACP, CAH, PLS)
Cinétique et dégradation
Qualité de l'eau
Écotoxicologie
Identification par SM
Séquences et phylogénie
Cartes de contrôle qualité
Analyse spatiale
Créateur de graphiques
Modèles mixtes et GLM
Puissance et taille d'échantillon
Modèles et lots
Rapport
Aide
Données
Langue
Charger CSV / Excel
ou charger un exemple
Charger l'exemple
Projet (enregistrer / ouvrir)
Nom du projet
Préparer le fichier du projet
Ouvrir un projet
Ouvrir le projet
Enregistrement automatique sur cet ordinateur
Paramètres des graphiques
Style des graphiques
Format d'export (icône appareil photo)
Taille d'export
Résolution d'export (échelle)
Comment utiliser cette page
Télécharger le tableau (CSV)
Télécharger Excel
Ajouter le tableau au rapport
Ajouter le graphique au rapport
Modifier le graphique
Titre
Titre de l'axe X
Titre de l'axe Y
Axe X logarithmique
Axe Y logarithmique
Quadrillage
Taille de police
Hauteur (px)
Légende
Réinitialiser
Expliquer
Appliquer les modifications
Télécharger les données (CSV)
Types de colonnes
Chargez d'abord un fichier de données ou choisissez un exemple dans la barre latérale.
Étalonnage et validation de méthode
Plans d'expériences (DoE)
Analyse multivariée (chimiométrie)
Qualité de l'eau — nutriments, charge organique et anions
Écotoxicologie — concentrations d'effet, PNEC, risque et NQE
Cartes de contrôle qualité
Analyse spatiale (cartes, points chauds, interpolation)
Aide — comment utiliser JILFEMA
Que souhaitez-vous faire ?
Discussion et suggestions (assistant hors ligne)
Parcourir l'aide et les graphiques de démonstration
Recherche rapide
Questions et pistes à essayer
Effacer la discussion
Mémoriser mes questions sur cet ordinateur
Que puis-je faire avec mes données ?
Titre du rapport
Auteur
Date
Ajouter une section
Titre de section
Texte""")
T["pt"] = ("Português", "Portuguese", """Dados
Estatística descritiva
Testes de hipóteses
Correlação e regressão
Calibração e validação
Planejamento de experimentos
Multivariada (PCA, HCA, PLS)
Cinética e degradação
Qualidade da água
Ecotoxicologia
Identificação por EM
Sequências e filogenia
Gráficos de controle de qualidade
Análise espacial
Construtor de gráficos
Modelos mistos e GLM
Poder e tamanho amostral
Modelos e lotes
Relatório
Ajuda
Dados
Idioma
Carregar CSV / Excel
ou carregar um exemplo
Carregar exemplo
Projeto (salvar / abrir)
Nome do projeto
Preparar o arquivo do projeto
Abrir um projeto
Abrir o projeto
Salvar automaticamente neste computador
Configurações de gráficos
Estilo do gráfico
Formato de exportação (ícone da câmera)
Tamanho da exportação
Resolução da exportação (escala)
Como usar esta página
Baixar tabela (CSV)
Baixar Excel
Adicionar tabela ao relatório
Adicionar gráfico ao relatório
Editar gráfico
Título
Título do eixo X
Título do eixo Y
Eixo X logarítmico
Eixo Y logarítmico
Linhas de grade
Tamanho da fonte
Altura (px)
Legenda
Redefinir
Explicar
Aplicar alterações
Baixar dados (CSV)
Tipos de coluna
Primeiro carregue um arquivo de dados ou escolha um exemplo na barra lateral.
Calibração e validação de métodos
Planejamento de experimentos (DoE)
Análise multivariada (quimiometria)
Qualidade da água — nutrientes, carga orgânica e ânions
Ecotoxicologia — concentrações de efeito, PNEC, risco e NQA
Gráficos de controle de qualidade
Análise espacial (mapas, pontos quentes, interpolação)
Ajuda — como usar o JILFEMA
O que você gostaria de fazer?
Chat e sugestões (assistente offline)
Navegar na ajuda e gráficos de demonstração
Pesquisa rápida
Perguntas e o que tentar
Limpar o chat
Lembrar minhas perguntas neste computador
O que posso fazer com meus dados?
Título do relatório
Autor
Data
Adicionar seção
Cabeçalho
Texto""")
T["de"] = ("Deutsch", "German", """Daten
Deskriptive Statistik
Hypothesentests
Korrelation und Regression
Kalibrierung und Validierung
Versuchsplanung
Multivariat (PCA, HCA, PLS)
Kinetik und Abbau
Wasserqualität
Ökotoxikologie
MS-Identifizierung
Sequenzen und Phylogenie
QC-Regelkarten
Räumliche Analyse
Diagramm-Editor
Gemischte Modelle und GLM
Teststärke und Stichprobenumfang
Vorlagen und Stapelverarbeitung
Bericht
Hilfe
Daten
Sprache
CSV / Excel laden
…oder ein Beispiel laden
Beispiel laden
Projekt (speichern / öffnen)
Projektname
Projektdatei vorbereiten
Projekt öffnen
Das Projekt öffnen
Automatisch auf diesem Computer speichern
Diagrammeinstellungen
Diagrammstil
Exportformat (Kamerasymbol)
Exportgröße
Exportauflösung (Faktor)
So verwenden Sie diese Seite
Tabelle herunterladen (CSV)
Excel herunterladen
Tabelle zum Bericht hinzufügen
Diagramm zum Bericht hinzufügen
Diagramm bearbeiten
Titel
Titel der X-Achse
Titel der Y-Achse
Logarithmische X-Achse
Logarithmische Y-Achse
Gitterlinien
Schriftgröße
Höhe (px)
Legende
Zurücksetzen
Erklären
Änderungen übernehmen
Daten herunterladen (CSV)
Spaltentypen
Laden Sie zuerst eine Datendatei oder wählen Sie in der Seitenleiste ein Beispiel.
Kalibrierung und Methodenvalidierung
Versuchsplanung (DoE)
Multivariate Analyse (Chemometrie)
Wasserqualität — Nährstoffe, organische Belastung und Anionen
Ökotoxikologie — Effektkonzentrationen, PNEC, Risiko und UQN
Qualitätsregelkarten
Räumliche Analyse (Karten, Hotspots, Interpolation)
Hilfe — so verwenden Sie JILFEMA
Was möchten Sie tun?
Chat und Vorschläge (Offline-Assistent)
Hilfe und Beispieldiagramme durchsuchen
Schnellsuche
Fragen und Lösungsansätze
Chat leeren
Meine Fragen auf diesem Computer merken
Was kann ich mit meinen Daten machen?
Berichtstitel
Autor
Datum
Abschnitt hinzufügen
Überschrift
Text""")
T["ru"] = ("Русский", "Russian", """Данные
Описательная статистика
Проверка гипотез
Корреляция и регрессия
Калибровка и валидация
Планирование эксперимента
Многомерный анализ (PCA, HCA, PLS)
Кинетика и разложение
Качество воды
Экотоксикология
Идентификация МС
Последовательности и филогения
Контрольные карты качества
Пространственный анализ
Конструктор графиков
Смешанные модели и GLM
Мощность и объём выборки
Шаблоны и пакетная обработка
Отчёт
Справка
Данные
Язык
Загрузить CSV / Excel
…или загрузить пример
Загрузить пример
Проект (сохранить / открыть)
Название проекта
Подготовить файл проекта
Открыть проект
Открыть этот проект
Автосохранение на этом компьютере
Настройки графиков
Стиль графиков
Формат экспорта (значок камеры)
Размер экспорта
Разрешение экспорта (масштаб)
Как пользоваться этой страницей
Скачать таблицу (CSV)
Скачать Excel
Добавить таблицу в отчёт
Добавить график в отчёт
Изменить график
Заголовок
Подпись оси X
Подпись оси Y
Логарифмическая ось X
Логарифмическая ось Y
Линии сетки
Размер шрифта
Высота (px)
Легенда
Сбросить
Объяснить
Применить изменения
Скачать данные (CSV)
Типы столбцов
Сначала загрузите файл данных или выберите пример на боковой панели.
Калибровка и валидация методик
Планирование эксперимента (DoE)
Многомерный анализ (хемометрика)
Качество воды — биогенные вещества, органическая нагрузка и анионы
Экотоксикология — эффективные концентрации, PNEC, риск и нормативы качества
Контрольные карты качества
Пространственный анализ (карты, горячие точки, интерполяция)
Справка — как пользоваться JILFEMA
Что вы хотите сделать?
Чат и советы (офлайн-помощник)
Просмотр справки и демонстрационных графиков
Быстрый поиск
Вопросы и что попробовать
Очистить чат
Запоминать мои вопросы на этом компьютере
Что я могу сделать со своими данными?
Название отчёта
Автор
Дата
Добавить раздел
Заголовок раздела
Текст""")
T["zh"] = ("简体中文", "Chinese", """数据
描述性统计
假设检验
相关与回归
校准与验证
实验设计
多元分析 (PCA, HCA, PLS)
动力学与降解
水质
生态毒理学
质谱鉴定
序列与系统发育
质量控制图
空间分析
图表制作
混合模型与广义线性模型
检验效能与样本量
模板与批处理
报告
帮助
数据
语言
加载 CSV / Excel
…或加载示例
加载示例
项目（保存 / 打开）
项目名称
准备项目文件
打开项目
打开该项目
自动保存到本机
图表设置
图表样式
导出格式（相机图标）
导出尺寸
导出分辨率（倍数）
如何使用本页
下载表格 (CSV)
下载 Excel
将表格添加到报告
将图表添加到报告
编辑图表
标题
X 轴标题
Y 轴标题
X 轴取对数
Y 轴取对数
网格线
字号
高度 (px)
图例
重置
解释
应用修改
下载数据 (CSV)
列类型
请先在侧边栏加载数据文件或选择示例数据集。
校准与方法验证
实验设计 (DoE)
多元分析（化学计量学）
水质 — 营养盐、有机负荷与阴离子
生态毒理学 — 效应浓度、PNEC、风险与环境质量标准
质量控制图
空间分析（地图、热点、插值）
帮助 — 如何使用 JILFEMA
您想做什么？
聊天与建议（离线助手）
浏览帮助与示例图表
快速搜索
常见问题与解决办法
清空聊天
在本机记住我的问题
我的数据可以做什么？
报告标题
作者
日期
添加章节
标题
正文""")
T["ja"] = ("日本語", "Japanese", """データ
記述統計
仮説検定
相関と回帰
検量と妥当性確認
実験計画法
多変量解析 (PCA, HCA, PLS)
反応速度と分解
水質
生態毒性
MS 同定
配列と系統解析
QC 管理図
空間解析
グラフ作成
混合モデルと GLM
検出力とサンプルサイズ
テンプレートと一括処理
レポート
ヘルプ
データ
言語
CSV / Excel を読み込む
…または例を読み込む
例を読み込む
プロジェクト（保存 / 開く）
プロジェクト名
プロジェクトファイルを準備
プロジェクトを開く
このプロジェクトを開く
このコンピューターに自動保存
グラフ設定
グラフのスタイル
書き出し形式（カメラアイコン）
書き出しサイズ
書き出し解像度（倍率）
このページの使い方
表をダウンロード (CSV)
Excel をダウンロード
表をレポートに追加
グラフをレポートに追加
グラフを編集
タイトル
X 軸タイトル
Y 軸タイトル
X 軸を対数に
Y 軸を対数に
グリッド線
文字サイズ
高さ (px)
凡例
リセット
説明する
変更を適用
データをダウンロード (CSV)
列の型
まずサイドバーでデータファイルを読み込むか、例のデータセットを選んでください。
検量と分析法バリデーション
実験計画法 (DoE)
多変量解析（ケモメトリクス）
水質 — 栄養塩、有機物負荷、陰イオン
生態毒性 — 影響濃度、PNEC、リスク、環境基準
品質管理図
空間解析（地図、ホットスポット、内挿）
ヘルプ — JILFEMA の使い方
何をしたいですか？
チャットと提案（オフラインアシスタント）
ヘルプとデモグラフを見る
クイック検索
よくある質問と試すこと
チャットを消去
このコンピューターに質問を記憶する
自分のデータで何ができますか？
レポートのタイトル
作成者
日付
セクションを追加
見出し
本文""")
T["hi"] = ("हिन्दी", "Hindi", """डेटा
वर्णनात्मक सांख्यिकी
परिकल्पना परीक्षण
सहसंबंध और प्रतिगमन
अंशांकन और सत्यापन
प्रयोगों की रूपरेखा
बहुचर विश्लेषण (PCA, HCA, PLS)
गतिकी और अपघटन
जल गुणवत्ता
पारिस्थितिक विषविज्ञान
MS पहचान
अनुक्रम और वंशावली
गुणवत्ता नियंत्रण चार्ट
स्थानिक विश्लेषण
चार्ट निर्माता
मिश्रित मॉडल और GLM
सांख्यिकीय शक्ति और नमूना आकार
टेम्पलेट और बैच
रिपोर्ट
सहायता
डेटा
भाषा
CSV / Excel लोड करें
…या एक उदाहरण लोड करें
उदाहरण लोड करें
प्रोजेक्ट (सहेजें / खोलें)
प्रोजेक्ट का नाम
प्रोजेक्ट फ़ाइल तैयार करें
प्रोजेक्ट खोलें
यह प्रोजेक्ट खोलें
इस कंप्यूटर पर स्वतः सहेजें
चार्ट सेटिंग्स
चार्ट शैली
निर्यात प्रारूप (कैमरा आइकन)
निर्यात आकार
निर्यात रेज़ोल्यूशन (स्केल)
इस पेज का उपयोग कैसे करें
तालिका डाउनलोड करें (CSV)
Excel डाउनलोड करें
तालिका रिपोर्ट में जोड़ें
चार्ट रिपोर्ट में जोड़ें
चार्ट संपादित करें
शीर्षक
X-अक्ष शीर्षक
Y-अक्ष शीर्षक
लघुगणकीय X-अक्ष
लघुगणकीय Y-अक्ष
ग्रिड रेखाएँ
फ़ॉन्ट आकार
ऊँचाई (px)
संकेत-सूची
रीसेट करें
समझाएँ
बदलाव लागू करें
डेटा डाउनलोड करें (CSV)
स्तंभ प्रकार
पहले साइडबार में डेटा फ़ाइल लोड करें या उदाहरण डेटासेट चुनें।
अंशांकन और विधि सत्यापन
प्रयोगों की रूपरेखा (DoE)
बहुचर विश्लेषण (रसायनमिति)
जल गुणवत्ता — पोषक तत्व, कार्बनिक भार और ऋणायन
पारिस्थितिक विषविज्ञान — प्रभाव सांद्रता, PNEC, जोखिम और गुणवत्ता मानक
गुणवत्ता नियंत्रण चार्ट
स्थानिक विश्लेषण (मानचित्र, हॉट स्पॉट, अंतर्वेशन)
सहायता — JILFEMA का उपयोग कैसे करें
आप क्या करना चाहेंगे?
चैट और सुझाव (ऑफ़लाइन सहायक)
सहायता और डेमो चार्ट देखें
त्वरित खोज
प्रश्न और क्या आज़माएँ
चैट साफ़ करें
इस कंप्यूटर पर मेरे प्रश्न याद रखें
मैं अपने डेटा से क्या कर सकता/सकती हूँ?
रिपोर्ट का शीर्षक
लेखक
तारीख
अनुभाग जोड़ें
शीर्षक
पाठ""")
T["ar"] = ("العربية", "Arabic", """البيانات
الإحصاء الوصفي
اختبارات الفرضيات
الارتباط والانحدار
المعايرة والتحقق
تصميم التجارب
التحليل متعدد المتغيرات (PCA, HCA, PLS)
الحركية والتحلل
جودة المياه
السمية البيئية
التعرف بمطياف الكتلة
التسلسلات وعلم الوراثة التطوري
مخططات ضبط الجودة
التحليل المكاني
منشئ المخططات
النماذج المختلطة و GLM
القوة الإحصائية وحجم العينة
القوالب والمعالجة الدفعية
التقرير
المساعدة
البيانات
اللغة
تحميل CSV / Excel
…أو تحميل مثال
تحميل المثال
المشروع (حفظ / فتح)
اسم المشروع
تجهيز ملف المشروع
فتح مشروع
فتح المشروع
الحفظ التلقائي على هذا الحاسوب
إعدادات المخططات
نمط المخطط
صيغة التصدير (أيقونة الكاميرا)
حجم التصدير
دقة التصدير (المقياس)
كيفية استخدام هذه الصفحة
تنزيل الجدول (CSV)
تنزيل Excel
إضافة الجدول إلى التقرير
إضافة المخطط إلى التقرير
تعديل المخطط
العنوان
عنوان المحور X
عنوان المحور Y
محور X لوغاريتمي
محور Y لوغاريتمي
خطوط الشبكة
حجم الخط
الارتفاع (px)
وسيلة الإيضاح
إعادة الضبط
اشرح
تطبيق التعديلات
تنزيل البيانات (CSV)
أنواع الأعمدة
حمّل ملف بيانات أولاً أو اختر مجموعة بيانات مثالية من الشريط الجانبي.
المعايرة والتحقق من صحة الطريقة
تصميم التجارب (DoE)
التحليل متعدد المتغيرات (القياسات الكيميائية)
جودة المياه — المغذيات والحمل العضوي والأنيونات
السمية البيئية — تراكيز التأثير و PNEC والمخاطر ومعايير الجودة البيئية
مخططات ضبط الجودة
التحليل المكاني (خرائط، بؤر ساخنة، استيفاء)
المساعدة — كيفية استخدام JILFEMA
ماذا تريد أن تفعل؟
الدردشة والاقتراحات (مساعد دون اتصال)
تصفح المساعدة والمخططات التوضيحية
بحث سريع
أسئلة وما يمكن تجربته
مسح الدردشة
تذكّر أسئلتي على هذا الحاسوب
ماذا يمكنني أن أفعل ببياناتي؟
عنوان التقرير
المؤلف
التاريخ
إضافة قسم
عنوان القسم
النص""")
T["ur"] = ("اردو", "Urdu", """ڈیٹا
وضاحتی شماریات
مفروضے کی جانچ
باہمی تعلق اور رجعت
کیلیبریشن اور توثیق
تجربات کی منصوبہ بندی
کثیر متغیر تجزیہ (PCA, HCA, PLS)
حرکیات اور انحطاط
پانی کا معیار
ماحولیاتی زہریات
MS شناخت
سلسلے اور شجرہ نسب
معیار کنٹرول چارٹ
مکانی تجزیہ
چارٹ ساز
مخلوط ماڈل اور GLM
طاقت اور نمونے کا حجم
سانچے اور بیچ
رپورٹ
مدد
ڈیٹا
زبان
CSV / Excel لوڈ کریں
…یا ایک مثال لوڈ کریں
مثال لوڈ کریں
پروجیکٹ (محفوظ کریں / کھولیں)
پروجیکٹ کا نام
پروجیکٹ فائل تیار کریں
پروجیکٹ کھولیں
یہ پروجیکٹ کھولیں
اس کمپیوٹر پر خودکار محفوظ کریں
چارٹ کی ترتیبات
چارٹ کا انداز
برآمد کی شکل (کیمرہ آئیکن)
برآمد کا سائز
برآمد کی ریزولوشن (پیمانہ)
اس صفحے کو کیسے استعمال کریں
جدول ڈاؤن لوڈ کریں (CSV)
Excel ڈاؤن لوڈ کریں
جدول رپورٹ میں شامل کریں
چارٹ رپورٹ میں شامل کریں
چارٹ میں ترمیم کریں
عنوان
X محور کا عنوان
Y محور کا عنوان
لوگارتھمی X محور
لوگارتھمی Y محور
گرڈ لائنیں
فونٹ کا سائز
اونچائی (px)
اشاریہ
دوبارہ ترتیب دیں
وضاحت کریں
ترامیم لاگو کریں
ڈیٹا ڈاؤن لوڈ کریں (CSV)
کالم کی اقسام
پہلے سائیڈبار میں ڈیٹا فائل لوڈ کریں یا مثال کا ڈیٹاسیٹ منتخب کریں۔
کیلیبریشن اور طریقہ کار کی توثیق
تجربات کی منصوبہ بندی (DoE)
کثیر متغیر تجزیہ (کیمو میٹرکس)
پانی کا معیار — غذائی اجزاء، نامیاتی بوجھ اور منفی آئن
ماحولیاتی زہریات — اثر کی ارتکاز، PNEC، خطرہ اور معیارات
معیار کنٹرول چارٹ
مکانی تجزیہ (نقشے، ہاٹ اسپاٹ، درمیانی قدریں)
مدد — JILFEMA کیسے استعمال کریں
آپ کیا کرنا چاہیں گے؟
گفتگو اور تجاویز (آف لائن معاون)
مدد اور نمونہ چارٹ دیکھیں
فوری تلاش
سوالات اور کیا آزمائیں
گفتگو صاف کریں
میرے سوالات اس کمپیوٹر پر یاد رکھیں
میں اپنے ڈیٹا کے ساتھ کیا کر سکتا ہوں؟
رپورٹ کا عنوان
مصنف
تاریخ
حصہ شامل کریں
سرخی
متن""")
T["bn"] = ("বাংলা", "Bengali", """ডেটা
বর্ণনামূলক পরিসংখ্যান
প্রকল্প অনুমান পরীক্ষা
সহসম্পর্ক ও রিগ্রেশন
ক্যালিব্রেশন ও যাচাইকরণ
পরীক্ষার নকশা
বহুচলক বিশ্লেষণ (PCA, HCA, PLS)
গতিবিদ্যা ও অবক্ষয়
পানির গুণমান
পরিবেশগত বিষবিদ্যা
MS শনাক্তকরণ
অনুক্রম ও জাতিজনি
মান নিয়ন্ত্রণ চার্ট
স্থানিক বিশ্লেষণ
চার্ট নির্মাতা
মিশ্র মডেল ও GLM
পরিসংখ্যানিক শক্তি ও নমুনার আকার
টেমপ্লেট ও ব্যাচ
প্রতিবেদন
সহায়তা
ডেটা
ভাষা
CSV / Excel লোড করুন
…অথবা একটি উদাহরণ লোড করুন
উদাহরণ লোড করুন
প্রকল্প (সংরক্ষণ / খুলুন)
প্রকল্পের নাম
প্রকল্প ফাইল প্রস্তুত করুন
একটি প্রকল্প খুলুন
প্রকল্পটি খুলুন
এই কম্পিউটারে স্বয়ংক্রিয়ভাবে সংরক্ষণ
চার্ট সেটিংস
চার্টের ধরন
রপ্তানির ফরম্যাট (ক্যামেরা আইকন)
রপ্তানির আকার
রপ্তানির রেজোলিউশন (স্কেল)
এই পৃষ্ঠাটি কীভাবে ব্যবহার করবেন
সারণি ডাউনলোড করুন (CSV)
Excel ডাউনলোড করুন
সারণি প্রতিবেদনে যোগ করুন
চার্ট প্রতিবেদনে যোগ করুন
চার্ট সম্পাদনা করুন
শিরোনাম
X-অক্ষের শিরোনাম
Y-অক্ষের শিরোনাম
লগারিদমিক X-অক্ষ
লগারিদমিক Y-অক্ষ
গ্রিড লাইন
ফন্টের আকার
উচ্চতা (px)
নির্দেশিকা
পুনরায় সেট করুন
ব্যাখ্যা করুন
পরিবর্তন প্রয়োগ করুন
ডেটা ডাউনলোড করুন (CSV)
কলামের ধরন
প্রথমে সাইডবারে একটি ডেটা ফাইল লোড করুন বা একটি উদাহরণ ডেটাসেট বেছে নিন।
ক্যালিব্রেশন ও পদ্ধতি যাচাইকরণ
পরীক্ষার নকশা (DoE)
বহুচলক বিশ্লেষণ (কেমোমেট্রিক্স)
পানির গুণমান — পুষ্টি উপাদান, জৈব ভার ও অ্যানায়ন
পরিবেশগত বিষবিদ্যা — প্রভাব ঘনত্ব, PNEC, ঝুঁকি ও মানদণ্ড
মান নিয়ন্ত্রণ চার্ট
স্থানিক বিশ্লেষণ (মানচিত্র, হট স্পট, অন্তর্বেশন)
সহায়তা — JILFEMA কীভাবে ব্যবহার করবেন
আপনি কী করতে চান?
চ্যাট ও পরামর্শ (অফলাইন সহকারী)
সহায়তা ও ডেমো চার্ট দেখুন
দ্রুত অনুসন্ধান
প্রশ্ন ও কী চেষ্টা করবেন
চ্যাট মুছুন
এই কম্পিউটারে আমার প্রশ্ন মনে রাখুন
আমার ডেটা দিয়ে আমি কী করতে পারি?
প্রতিবেদনের শিরোনাম
লেখক
তারিখ
অংশ যোগ করুন
শিরোনাম
লেখা""")
T["id"] = ("Bahasa Indonesia", "Indonesian", """Data
Statistik deskriptif
Uji hipotesis
Korelasi & regresi
Kalibrasi & validasi
Rancangan percobaan
Multivariat (PCA, HCA, PLS)
Kinetika & degradasi
Kualitas air
Ekotoksikologi
Identifikasi MS
Sekuens & filogeni
Bagan kendali mutu
Analisis spasial
Pembuat grafik
Model campuran & GLM
Daya uji & ukuran sampel
Templat & batch
Laporan
Bantuan
Data
Bahasa
Muat CSV / Excel
…atau muat contoh
Muat contoh
Proyek (simpan / buka)
Nama proyek
Siapkan berkas proyek
Buka proyek
Buka proyek ini
Simpan otomatis di komputer ini
Pengaturan grafik
Gaya grafik
Format ekspor (ikon kamera)
Ukuran ekspor
Resolusi ekspor (skala)
Cara menggunakan halaman ini
Unduh tabel (CSV)
Unduh Excel
Tambahkan tabel ke laporan
Tambahkan grafik ke laporan
Sunting grafik
Judul
Judul sumbu X
Judul sumbu Y
Sumbu X logaritmik
Sumbu Y logaritmik
Garis kisi
Ukuran huruf
Tinggi (px)
Legenda
Atur ulang
Jelaskan
Terapkan perubahan
Unduh data (CSV)
Tipe kolom
Muat berkas data atau pilih contoh dataset di bilah samping terlebih dahulu.
Kalibrasi & validasi metode
Rancangan percobaan (DoE)
Analisis multivariat (kemometrika)
Kualitas air — nutrien, beban organik, dan anion
Ekotoksikologi — konsentrasi efek, PNEC, risiko, dan baku mutu
Bagan kendali mutu
Analisis spasial (peta, titik panas, interpolasi)
Bantuan — cara menggunakan JILFEMA
Apa yang ingin Anda lakukan?
Obrolan & saran (asisten luring)
Jelajahi bantuan & grafik demo
Pencarian cepat
Pertanyaan & yang bisa dicoba
Hapus obrolan
Ingat pertanyaan saya di komputer ini
Apa yang bisa saya lakukan dengan data saya?
Judul laporan
Penulis
Tanggal
Tambah bagian
Judul bagian
Teks""")
T["tr"] = ("Türkçe", "Turkish", """Veri
Tanımlayıcı istatistik
Hipotez testleri
Korelasyon ve regresyon
Kalibrasyon ve doğrulama
Deney tasarımı
Çok değişkenli (PCA, HCA, PLS)
Kinetik ve bozunma
Su kalitesi
Ekotoksikoloji
MS tanımlama
Diziler ve filogeni
Kalite kontrol çizelgeleri
Mekânsal analiz
Grafik oluşturucu
Karma modeller ve GLM
Güç ve örneklem büyüklüğü
Şablonlar ve toplu işlem
Rapor
Yardım
Veri
Dil
CSV / Excel yükle
…veya bir örnek yükle
Örneği yükle
Proje (kaydet / aç)
Proje adı
Proje dosyasını hazırla
Bir proje aç
Projeyi aç
Bu bilgisayara otomatik kaydet
Grafik ayarları
Grafik stili
Dışa aktarma biçimi (kamera simgesi)
Dışa aktarma boyutu
Dışa aktarma çözünürlüğü (ölçek)
Bu sayfa nasıl kullanılır
Tabloyu indir (CSV)
Excel indir
Tabloyu rapora ekle
Grafiği rapora ekle
Grafiği düzenle
Başlık
X ekseni başlığı
Y ekseni başlığı
Logaritmik X ekseni
Logaritmik Y ekseni
Izgara çizgileri
Yazı tipi boyutu
Yükseklik (px)
Açıklama
Sıfırla
Açıkla
Değişiklikleri uygula
Veriyi indir (CSV)
Sütun türleri
Önce kenar çubuğundan bir veri dosyası yükleyin veya bir örnek veri seti seçin.
Kalibrasyon ve yöntem doğrulama
Deney tasarımı (DoE)
Çok değişkenli analiz (kemometri)
Su kalitesi — besin elementleri, organik yük ve anyonlar
Ekotoksikoloji — etki konsantrasyonları, PNEC, risk ve kalite standartları
Kalite kontrol çizelgeleri
Mekânsal analiz (haritalar, sıcak noktalar, enterpolasyon)
Yardım — JILFEMA nasıl kullanılır
Ne yapmak istersiniz?
Sohbet ve öneriler (çevrimdışı asistan)
Yardıma ve örnek grafiklere göz atın
Hızlı arama
Sorular ve denenecekler
Sohbeti temizle
Sorularımı bu bilgisayarda hatırla
Verilerimle ne yapabilirim?
Rapor başlığı
Yazar
Tarih
Bölüm ekle
Bölüm başlığı
Metin""")
T["sw"] = ("Kiswahili", "Swahili", """Data
Takwimu za maelezo
Majaribio ya dhana
Uhusiano na urejeshaji
Urekebishaji na uthibitishaji
Usanifu wa majaribio
Uchambuzi wa vigezo vingi (PCA, HCA, PLS)
Kinetiki na uozaji
Ubora wa maji
Ekotoksikolojia
Utambuzi wa MS
Mfuatano na filojenia
Chati za udhibiti wa ubora
Uchambuzi wa kijiografia
Kiunda chati
Miundo mseto na GLM
Nguvu na ukubwa wa sampuli
Violezo na bechi
Ripoti
Msaada
Data
Lugha
Pakia CSV / Excel
…au pakia mfano
Pakia mfano
Mradi (hifadhi / fungua)
Jina la mradi
Andaa faili la mradi
Fungua mradi
Fungua mradi huu
Hifadhi kiotomatiki kwenye kompyuta hii
Mipangilio ya chati
Mtindo wa chati
Muundo wa kuhamisha (ikoni ya kamera)
Ukubwa wa kuhamisha
Ubora wa kuhamisha (kipimo)
Jinsi ya kutumia ukurasa huu
Pakua jedwali (CSV)
Pakua Excel
Ongeza jedwali kwenye ripoti
Ongeza chati kwenye ripoti
Hariri chati
Kichwa
Kichwa cha mhimili X
Kichwa cha mhimili Y
Mhimili X wa logariti
Mhimili Y wa logariti
Mistari ya gridi
Ukubwa wa herufi
Urefu (px)
Ufunguo
Weka upya
Eleza
Tumia mabadiliko
Pakua data (CSV)
Aina za safu
Kwanza pakia faili la data au chagua seti ya data ya mfano kwenye upau wa kando.
Urekebishaji na uthibitishaji wa mbinu
Usanifu wa majaribio (DoE)
Uchambuzi wa vigezo vingi (kemometriki)
Ubora wa maji — virutubisho, mzigo wa kikaboni na anioni
Ekotoksikolojia — viwango vya athari, PNEC, hatari na viwango vya ubora
Chati za udhibiti wa ubora
Uchambuzi wa kijiografia (ramani, maeneo hatari, ukadiriaji)
Msaada — jinsi ya kutumia JILFEMA
Ungependa kufanya nini?
Gumzo na mapendekezo (msaidizi bila mtandao)
Vinjari msaada na chati za mfano
Utafutaji wa haraka
Maswali na cha kujaribu
Futa gumzo
Kumbuka maswali yangu kwenye kompyuta hii
Ninaweza kufanya nini na data yangu?
Kichwa cha ripoti
Mwandishi
Tarehe
Ongeza sehemu
Kichwa cha sehemu
Maandishi""")
T["ha"] = ("Hausa", "Hausa", """Bayanai
Kididdigar bayani
Gwaje-gwajen hasashe
Dangantaka da koma-baya
Daidaitawa da tabbatarwa
Tsarin gwaje-gwaje
Nazarin masu canji da yawa (PCA, HCA, PLS)
Saurin sauyi da ruɓewa
Ingancin ruwa
Gubar muhalli
Gane MS
Jerin kwayoyin halitta da asali
Jadawalin sarrafa inganci
Nazarin wuri
Mai ƙirƙirar jadawali
Samfura masu gauraye da GLM
Ƙarfi da girman samfuri
Samfura da aiki a rukuni
Rahoto
Taimako
Bayanai
Harshe
Loda CSV / Excel
…ko loda misali
Loda misali
Aiki (ajiye / buɗe)
Sunan aiki
Shirya fayil ɗin aiki
Buɗe aiki
Buɗe wannan aiki
Ajiye kai tsaye a wannan kwamfuta
Saitunan jadawali
Salon jadawali
Tsarin fitarwa (alamar kyamara)
Girman fitarwa
Ingancin fitarwa (ma'auni)
Yadda ake amfani da wannan shafi
Sauke tebur (CSV)
Sauke Excel
Ƙara tebur cikin rahoto
Ƙara jadawali cikin rahoto
Gyara jadawali
Take
Taken layin X
Taken layin Y
Layin X na logarithm
Layin Y na logarithm
Layukan raga
Girman rubutu
Tsawo (px)
Bayanin alamomi
Sake saiti
Bayyana
Aiwatar da gyare-gyare
Sauke bayanai (CSV)
Nau'ikan ginshiƙi
Da farko loda fayil ɗin bayanai ko zaɓi misali a gefen shafi.
Daidaitawa da tabbatar da hanya
Tsarin gwaje-gwaje (DoE)
Nazarin masu canji da yawa (kemometrics)
Ingancin ruwa — sinadaran gina jiki, nauyin abubuwan halitta da aniyon
Gubar muhalli — matakan tasiri, PNEC, haɗari da ma'aunin inganci
Jadawalin sarrafa inganci
Nazarin wuri (taswirori, wuraren zafi, ƙiyasin tsakani)
Taimako — yadda ake amfani da JILFEMA
Me kake so ka yi?
Hira da shawarwari (mataimaki ba tare da intanet ba)
Duba taimako da jadawalin misali
Bincike mai sauri
Tambayoyi da abin da za a gwada
Share hira
Tuna tambayoyina a wannan kwamfuta
Me zan iya yi da bayanaina?
Taken rahoto
Marubuci
Kwanan wata
Ƙara sashe
Kanun sashe
Rubutu""")
T["yo"] = ("Yorùbá", "Yoruba", """Dátà
Ìṣirò àpèjúwe
Àwọn ìdánwò àbá
Ìbáṣepọ̀ àti ìpadàsẹ́yìn
Ìwọ̀nsọ̀tọ̀ àti ìfọwọ́sí
Ìgbékalẹ̀ àwọn àdánwò
Ìtúpalẹ̀ oníyípadà púpọ̀ (PCA, HCA, PLS)
Ìyára ìyípadà àti ìbàjẹ́
Dídára omi
Májèlé àyíká
Ìdánimọ̀ MS
Àwọn ọ̀wọ́ àti ìtàn ìran
Àwọn àtẹ ìṣàkóso dídára
Ìtúpalẹ̀ ibùdó
Olùkọ́ àtẹ
Àwọn àwòṣe àdàpọ̀ àti GLM
Agbára àti iye àpẹẹrẹ
Àwọn àwòṣe àti iṣẹ́ àkójọ
Ìròyìn
Ìrànlọ́wọ́
Dátà
Èdè
Gbé CSV / Excel wọlé
…tàbí gbé àpẹẹrẹ wọlé
Gbé àpẹẹrẹ wọlé
Iṣẹ́ àkànṣe (fipamọ́ / ṣí)
Orúkọ iṣẹ́ àkànṣe
Ṣètò fáìlì iṣẹ́ àkànṣe
Ṣí iṣẹ́ àkànṣe kan
Ṣí iṣẹ́ àkànṣe náà
Fipamọ́ fúnra rẹ̀ sórí kọ̀ǹpútà yìí
Ètò àtẹ
Ìrísí àtẹ
Ọ̀nà ìgbéjáde (àmì kámẹ́rà)
Ìwọ̀n ìgbéjáde
Ìmọ́lẹ̀ ìgbéjáde (ìwọ̀n)
Bí a ṣe ń lo ojú-ìwé yìí
Ṣe ìgbàsílẹ̀ tábìlì (CSV)
Ṣe ìgbàsílẹ̀ Excel
Fi tábìlì kún ìròyìn
Fi àtẹ kún ìròyìn
Ṣàtúnṣe àtẹ
Àkọlé
Àkọlé ìlà X
Àkọlé ìlà Y
Ìlà X lọ́gàrídìmù
Ìlà Y lọ́gàrídìmù
Àwọn ìlà àwọ̀n
Ìwọ̀n ìkọ̀wé
Gíga (px)
Atọ́ka
Tún ṣètò
Ṣàlàyé
Lo àwọn àtúnṣe
Ṣe ìgbàsílẹ̀ dátà (CSV)
Irú àwọn ọwọ̀n
Kọ́kọ́ gbé fáìlì dátà wọlé tàbí yan àpẹẹrẹ ní ẹ̀gbẹ́ ojú-ìwé.
Ìwọ̀nsọ̀tọ̀ àti ìfọwọ́sí ọ̀nà
Ìgbékalẹ̀ àwọn àdánwò (DoE)
Ìtúpalẹ̀ oníyípadà púpọ̀ (kẹ́mọ́mẹ́tíríìkì)
Dídára omi — àwọn èròjà oúnjẹ, ẹrù ohun alààyè àti anion
Májèlé àyíká — ìfọkànsí ipa, PNEC, ewu àti ìlànà dídára
Àwọn àtẹ ìṣàkóso dídára
Ìtúpalẹ̀ ibùdó (àwọn máàpù, àwọn ibi gbígbóná, àfojúdi)
Ìrànlọ́wọ́ — bí a ṣe ń lo JILFEMA
Kí ni o fẹ́ ṣe?
Ìjíròrò àti àbá (olùrànlọ́wọ́ láìsí ayélujára)
Wo ìrànlọ́wọ́ àti àwọn àtẹ àpẹẹrẹ
Ìwádìí kíákíá
Àwọn ìbéèrè àti ohun tí o lè gbìyànjú
Pa ìjíròrò rẹ́
Rántí àwọn ìbéèrè mi lórí kọ̀ǹpútà yìí
Kí ni mo lè ṣe pẹ̀lú dátà mi?
Àkọlé ìròyìn
Òǹkọ̀wé
Ọjọ́
Fi apá kún un
Àkọlé apá
Ọ̀rọ̀""")
T["ig"] = ("Igbo", "Igbo", """Data
Mgbakọ nkọwa
Ule echiche
Njikọ na nlọghachi azụ
Nhazi ọtụtụ na nkwado
Nhazi nnwale
Nyocha ọtụtụ ihe na-agbanwe (PCA, HCA, PLS)
Ọsọ mgbanwe na mmebi
Ịdị mma mmiri
Nsi gburugburu ebe obibi
Nchọpụta MS
Usoro na akụkọ ọmụmụ
Eserese njikwa ịdị mma
Nyocha ebe
Onye na-emepụta eserese
Ụdị ngwakọta na GLM
Ike na ọnụọgụ ihe nlele
Ụkpụrụ na ọrụ n'otu
Akụkọ
Enyemaka
Data
Asụsụ
Bulite CSV / Excel
…ma ọ bụ bulite ihe atụ
Bulite ihe atụ
Ọrụ (chekwaa / mepee)
Aha ọrụ
Kwadebe faịlụ ọrụ
Mepee ọrụ
Mepee ọrụ a
Chekwaa onwe ya na kọmputa a
Ntọala eserese
Ụdị eserese
Ụdị mbupụ (akara igwefoto)
Nha mbupụ
Ịdị nkọ mbupụ (ọnụ ọgụgụ)
Otu esi eji ibe a
Budata tebụl (CSV)
Budata Excel
Tinye tebụl n'akụkọ
Tinye eserese n'akụkọ
Dezie eserese
Isiokwu
Isiokwu axis X
Isiokwu axis Y
Axis X logarithm
Axis Y logarithm
Ahịrị grid
Nha mkpụrụedemede
Ogo (px)
Nkọwa akara
Tọgharịa
Kọwaa
Tinye mgbanwe
Budata data (CSV)
Ụdị kọlụm
Buru ụzọ bulite faịlụ data ma ọ bụ họrọ ihe atụ n'akụkụ ibe.
Nhazi ọtụtụ na nkwado usoro
Nhazi nnwale (DoE)
Nyocha ọtụtụ ihe na-agbanwe (kemometrik)
Ịdị mma mmiri — nri osisi, ibu ihe ndụ na anion
Nsi gburugburu ebe obibi — ọkwa mmetụta, PNEC, ihe ize ndụ na ụkpụrụ ịdị mma
Eserese njikwa ịdị mma
Nyocha ebe (maapụ, ebe na-ekpo ọkụ, ntụgharị n'etiti)
Enyemaka — otu esi eji JILFEMA
Gịnị ka ị chọrọ ime?
Mkparịta ụka na ndụmọdụ (onye enyemaka na-enweghị ịntanetị)
Lelee enyemaka na eserese ngosi
Ọchụchọ ngwa ngwa
Ajụjụ na ihe ị ga-anwale
Hichapụ mkparịta ụka
Cheta ajụjụ m na kọmputa a
Gịnị ka m nwere ike iji data m mee?
Isiokwu akụkọ
Onye dere ya
Ụbọchị
Tinye ngalaba
Isiokwu ngalaba
Ederede""")


def prefix(en):
    """The emoji / symbols in front of an English text (kept in every language)."""
    m = re.match(r"^([^\w(]*)", en)
    return m.group(1) if m else ""


def build(lines):
    parts = [ln for ln in lines.strip("\n").split("\n")]
    n_p, n_u, n_t, n_h, n_r = len(PAGES), len(UI), len(TITLES), len(HELP), len(REPORT)
    assert len(parts) == n_p + n_u + n_t + n_h + n_r, len(parts)
    out = {}
    for en, tr in zip(ENGLISH, parts):
        pre = prefix(en)
        tr = tr.strip()
        if pre.startswith("…") and tr.startswith("…"):
            tr = tr[1:]
        out[en] = pre + tr
    for en, k in SAME_AS_PAGE.items():
        out[en] = out[PAGES[k]][len(prefix(PAGES[k])):]
    return out


def main():
    os.makedirs(OUT, exist_ok=True)
    reference = list(dict.fromkeys(ENGLISH + list(SAME_AS_PAGE)))
    with open(os.path.join(OUT, "_reference.json"), "w", encoding="utf-8") as fh:
        json.dump(reference, fh, ensure_ascii=False, indent=1)
    review = {"ha", "yo", "ig"}
    for code, (native, english, lines) in T.items():
        status = ("first draft by machine — please have a native speaker check it (❓ Help → 🌐 Translations)"
                  if code in review else "machine translation of the menus, buttons and page titles; "
                                         "corrections welcome")
        data = {"_meta": {"name": native, "english": english, "rtl": code in ("ar", "ur"), "status": status},
                "strings": build(lines)}
        with open(os.path.join(OUT, f"{code}.json"), "w", encoding="utf-8") as fh:
            json.dump(data, fh, ensure_ascii=False, indent=1)
    abua = {"_meta": {"name": "Abua", "english": "Abua", "rtl": False,
                      "status": "template: every text is empty (English is shown) until a native speaker fills it in",
                      "how": "Write the Abua text in each empty value; keep emojis, **bold** marks and units."},
            "strings": {en: "" for en in reference}}
    with open(os.path.join(OUT, "abn.json"), "w", encoding="utf-8") as fh:
        json.dump(abua, fh, ensure_ascii=False, indent=1)
    print(f"{len(T) + 1} files, {len(reference)} texts each")


if __name__ == "__main__":
    main()
