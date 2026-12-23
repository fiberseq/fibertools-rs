// Generated from ONNX "src/m6a_burn/three_two.onnx" by burn-import
use burn::nn::conv::Conv1d;
use burn::nn::conv::Conv1dConfig;
use burn::nn::Linear;
use burn::nn::LinearConfig;
use burn::nn::PaddingConfig1d;
use burn::record::BinBytesRecorder;
use burn::record::FullPrecisionSettings;
use burn::record::Recorder;
use burn::{
    module::Module,
    tensor::{backend::Backend, Tensor},
};

#[derive(Module, Debug)]
pub struct Model<B: Backend> {
    conv1d1: Conv1d<B>,
    conv1d2: Conv1d<B>,
    conv1d3: Conv1d<B>,
    gemm1: Linear<B>,
    gemm2: Linear<B>,
    phantom: core::marker::PhantomData<B>,
    device: burn::module::Ignored<B::Device>,
}

static EMBEDDED_STATES: &[u8] = include_bytes!("three_two.bin");

impl<B: Backend> Default for Model<B> {
    fn default() -> Self {
        Self::from_embedded(&Default::default())
    }
}

impl<B: Backend> Model<B> {
    pub fn from_embedded(device: &B::Device) -> Self {
        let record = BinBytesRecorder::<FullPrecisionSettings, &'static [u8]>::default()
            .load(EMBEDDED_STATES, device)
            .expect("Should decode state successfully");
        Self::new(device).load_record(record)
    }
}

impl<B: Backend> Model<B> {
    #[allow(unused_variables)]
    pub fn new(device: &B::Device) -> Self {
        let conv1d1 = Conv1dConfig::new(6, 30, 5)
            .with_stride(1)
            .with_padding(PaddingConfig1d::Valid)
            .with_dilation(1)
            .with_groups(1)
            .with_bias(true)
            .init(device);
        let conv1d2 = Conv1dConfig::new(30, 10, 5)
            .with_stride(1)
            .with_padding(PaddingConfig1d::Valid)
            .with_dilation(1)
            .with_groups(1)
            .with_bias(true)
            .init(device);
        let conv1d3 = Conv1dConfig::new(10, 5, 3)
            .with_stride(1)
            .with_padding(PaddingConfig1d::Valid)
            .with_dilation(1)
            .with_groups(1)
            .with_bias(true)
            .init(device);
        let gemm1 = LinearConfig::new(25, 5).with_bias(true).init(device);
        let gemm2 = LinearConfig::new(5, 2).with_bias(true).init(device);
        Self {
            conv1d1,
            conv1d2,
            conv1d3,
            gemm1,
            gemm2,
            phantom: core::marker::PhantomData,
            device: burn::module::Ignored(device.clone()),
        }
    }

    #[allow(clippy::let_and_return, clippy::approx_constant)]
    pub fn forward(&self, input1: Tensor<B, 3>) -> Tensor<B, 2> {
        let conv1d1_out1 = self.conv1d1.forward(input1);
        let relu1_out1 = burn::tensor::activation::relu(conv1d1_out1);
        let conv1d2_out1 = self.conv1d2.forward(relu1_out1);
        let relu2_out1 = burn::tensor::activation::relu(conv1d2_out1);
        let conv1d3_out1 = self.conv1d3.forward(relu2_out1);
        let relu3_out1 = burn::tensor::activation::relu(conv1d3_out1);
        let flatten1_out1 = {
            let leading_dim = relu3_out1.shape().dims[..1].iter().product::<usize>() as i32;
            relu3_out1.reshape::<2, _>([leading_dim, -1])
        };
        let gemm1_out1 = self.gemm1.forward(flatten1_out1);
        let relu4_out1 = burn::tensor::activation::relu(gemm1_out1);
        let gemm2_out1 = self.gemm2.forward(relu4_out1);
        let softmax1_out1 = burn::tensor::activation::softmax(gemm2_out1, 1);
        softmax1_out1
    }
}
