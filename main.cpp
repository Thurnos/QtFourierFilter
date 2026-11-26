#include <QtWidgets>
#include <fftw3.h>
#include <algorithm>
#include <cmath>
#include <memory>
#include <stdexcept>
#include <limits>

struct FFTFree { void operator()(fftw_complex* p) const { fftw_free(p); } };
using Buffer = std::unique_ptr<fftw_complex, FFTFree>;
struct Plan {
    fftw_plan p;
    ~Plan() { if (p) fftw_destroy_plan(p); }
};
struct Result { QImage spectrum, filtered; };

Result filterImage(const QImage& image, double cutoffPercent) {
    const QImage gray = image.convertToFormat(QImage::Format_Grayscale8);
    const int w = gray.width(), h = gray.height();
    if (gray.isNull()) throw std::runtime_error("Invalid image");
    const size_t n = size_t(w) * size_t(h);
    if (n > std::numeric_limits<size_t>::max()/sizeof(fftw_complex))
        throw std::runtime_error("Image too large");
    Buffer spatial(fftw_alloc_complex(n)), freq(fftw_alloc_complex(n));
    if (!spatial || !freq) throw std::runtime_error("Not enough memory");
    for (int y=0; y<h; ++y) {
        const uchar* row = gray.constScanLine(y);
        for (int x=0; x<w; ++x) {
            size_t k = size_t(y)*w+x;
            spatial.get()[k][0] = row[x];
            spatial.get()[k][1] = 0.0;
        }
    }
    Plan forward{fftw_plan_dft_2d(h,w,spatial.get(),freq.get(),FFTW_FORWARD,FFTW_ESTIMATE)};
    if (!forward.p) throw std::runtime_error("Cannot create forward FFT plan");
    fftw_execute(forward.p);

    // FFTW stores DC at (0,0). Wrap frequency indices around the origin.
    // Distances use cycles/pixel, so rectangular images are handled correctly.
    const double maxRadius = std::hypot(double(w/2)/w, double(h/2)/h);
    const double cutoff = maxRadius * cutoffPercent / 100.0;
    QImage spectrum(w,h,QImage::Format_Grayscale8);
    QImage filtered(w,h,QImage::Format_Grayscale8);
    if (spectrum.isNull() || filtered.isNull()) throw std::runtime_error("Cannot allocate output image");
    double maxLog = 0.0;
    for (size_t k=0; k<n; ++k)
        maxLog = std::max(maxLog, std::log1p(std::hypot(freq.get()[k][0],freq.get()[k][1])));
    for (int y=0; y<h; ++y) {
        const double fy = double(std::min(y,h-y))/h;
        for (int x=0; x<w; ++x) {
            const double fx = double(std::min(x,w-x))/w;
            const size_t k = size_t(y)*w+x;
            // FFT shift only for display (works for odd and even dimensions).
            const int sx = (x+w/2)%w, sy = (y+h/2)%h;
            const double mag = std::log1p(std::hypot(freq.get()[k][0],freq.get()[k][1]));
            spectrum.scanLine(sy)[sx] = uchar(maxLog>0 ? std::lround(255*mag/maxLog) : 0);
            if (cutoffPercent < 100.0 && std::hypot(fx,fy)>cutoff) {
                freq.get()[k][0]=0.0;
                freq.get()[k][1]=0.0;
            }
        }
    }
    Plan inverse{fftw_plan_dft_2d(h,w,freq.get(),spatial.get(),FFTW_BACKWARD,FFTW_ESTIMATE)};
    if (!inverse.p) throw std::runtime_error("Cannot create inverse FFT plan");
    fftw_execute(inverse.p);
    // FFTW does not normalize its inverse transform.
    for (int y=0; y<h; ++y) {
        uchar* row = filtered.scanLine(y);
        for (int x=0; x<w; ++x) {
            double value = spatial.get()[size_t(y)*w+x][0]/double(n);
            row[x] = uchar(std::lround(std::clamp(value,0.0,255.0)));
        }
    }
    return {spectrum,filtered};
}

class Window : public QWidget {
    QImage original, output, spectrum;
    QLabel *originalView, *spectrumView, *outputView, *status, *cutoffLabel;
    QSlider* slider;
    QPushButton *applyButton, *saveButton;
    static QLabel* imageView() {
        auto* label = new QLabel("No image");
        label->setAlignment(Qt::AlignCenter);
        label->setMinimumSize(200,220);
        label->setSizePolicy(QSizePolicy::Ignored,QSizePolicy::Ignored);
        label->setFrameShape(QFrame::StyledPanel);
        return label;
    }
    static void display(QLabel* label, const QImage& img) {
        if (!img.isNull()) label->setPixmap(QPixmap::fromImage(img).scaled(label->contentsRect().size(),Qt::KeepAspectRatio,Qt::SmoothTransformation));
    }
    void refresh() { display(originalView,original); display(spectrumView,spectrum); display(outputView,output); }
    void apply() {
        if (original.isNull()) return;
        try {
            QApplication::setOverrideCursor(Qt::WaitCursor);
            auto result = filterImage(original,slider->value());
            QApplication::restoreOverrideCursor();
            spectrum=result.spectrum; output=result.filtered;
            refresh(); saveButton->setEnabled(true);
            status->setText(QString("%1 × %2 pixels | Applied cutoff: %3% of maximum radial frequency").arg(original.width()).arg(original.height()).arg(slider->value()));
        } catch (const std::exception& e) {
            QApplication::restoreOverrideCursor();
            QMessageBox::critical(this,"FFT error",QString::fromUtf8(e.what()));
        }
    }
protected:
    void resizeEvent(QResizeEvent* event) override { QWidget::resizeEvent(event); refresh(); }
public:
    Window() {
        setWindowTitle("Fourier Image Filter — FFTW / Qt");
        resize(1080,560);
        auto* layout=new QVBoxLayout(this);
        auto* title=new QLabel("Frequency-domain image filtering");
        QFont font=title->font(); font.setPointSize(18); font.setBold(true); title->setFont(font); layout->addWidget(title);
        auto* controls=new QHBoxLayout;
        auto* openButton=new QPushButton("Open image");
        applyButton=new QPushButton("Apply filter"); saveButton=new QPushButton("Save result");
        applyButton->setEnabled(false); saveButton->setEnabled(false);
        slider=new QSlider(Qt::Horizontal); slider->setRange(0,100); slider->setValue(20);
        cutoffLabel=new QLabel("Cutoff: 20%");
        controls->addWidget(openButton); controls->addWidget(cutoffLabel); controls->addWidget(slider,1); controls->addWidget(applyButton); controls->addWidget(saveButton); layout->addLayout(controls);
        auto* views=new QHBoxLayout;
        originalView=imageView(); spectrumView=imageView(); outputView=imageView();
        auto addPanel=[&](const QString& name,QLabel* view){auto* panel=new QVBoxLayout; auto* heading=new QLabel(name); heading->setAlignment(Qt::AlignCenter); panel->addWidget(heading); panel->addWidget(view,1); views->addLayout(panel,1);};
        addPanel("Original grayscale",originalView); addPanel("Original DFT (log magnitude)",spectrumView); addPanel("Filtered image (IDFT)",outputView); layout->addLayout(views,1);
        status=new QLabel("Open an image to begin. 0% retains DC only; 100% retains all frequencies."); layout->addWidget(status);
        connect(slider,&QSlider::valueChanged,this,[this](int value){cutoffLabel->setText(QString("Cutoff: %1%").arg(value));});
        connect(applyButton,&QPushButton::clicked,this,[this]{apply();});
        connect(openButton,&QPushButton::clicked,this,[this]{
            auto path=QFileDialog::getOpenFileName(this,"Open image",{},"Images (*.png *.jpg *.jpeg *.bmp *.pgm *.tif *.tiff);;All files (*)");
            if(path.isEmpty()) return;
            QImageReader reader(path); reader.setAutoTransform(true); QImage img=reader.read();
            if(img.isNull()){QMessageBox::warning(this,"Open error",reader.errorString()); return;}
            original=img.convertToFormat(QImage::Format_Grayscale8); output=QImage(); spectrum=QImage();
            outputView->setText("No result"); spectrumView->setText("No spectrum"); saveButton->setEnabled(false);
            applyButton->setEnabled(true); refresh(); apply();
        });
        connect(saveButton,&QPushButton::clicked,this,[this]{
            auto path=QFileDialog::getSaveFileName(this,"Save filtered image","filtered.png","PNG image (*.png);;BMP image (*.bmp)");
            if(!path.isEmpty()&&!output.save(path)) QMessageBox::warning(this,"Save error","Could not save image.");
        });
    }
};
int main(int argc,char** argv) { QApplication app(argc,argv); Window window; window.show(); return app.exec(); }
