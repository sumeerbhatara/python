virtual task sync_gen_ocal_snr_rxgain(input bit podm);

	//SYNCGEN SOFT RESET assert and deassert
	spi_write(11'h166,16'h0004);
	spi_write(11'h165,16'h0054);
	//Reset the Syncgen clk div
	spi_read_data(11'h165,DATA);
	spi_write(11'h165,DATA | 16'h0002);
	spi_write(11'h165,DATA & {12'hFFF,4'b1101});
	
	
	//**************************14********************************
	spi_write(11'h12e,{p_sequencer.spi_cfg.dac_pattern_start_idx,4'b0000});//dac_pattern_start_idx=384

//**************************16********************************
	spi_write(11'h130,{10'd0,p_sequencer.spi_cfg.dac_pattern_iq_swap,p_sequencer.spi_cfg.dac_pattern_mode_en,
				  p_sequencer.spi_cfg.data_rate_mode,p_sequencer.spi_cfg.lvds_mode_en,1'b0});//dac_pattern_mode_en=1,dac_pattern_iq_swap==0



	spi_write(11'h168,1);//No of frames
	spi_write(11'h161,16'h0000);
	p_sequencer.tap_if.syncgen_crc=1; //sync gen writing start
	spi_write(11'h162,16'h0001);//Nseg
	spi_write(11'h162,16'h0000);//NA
 
        spi_write(`syncgen_reg2,16'h0001);//nreg
	//spi_write(`syncgen_reg2,p_sequencer.spi_cfg.no_of_chirps);//nchirp
	spi_write(`syncgen_reg2,16'h0002);//nchirp
	spi_write(`syncgen_reg2,16'h0FFF);//tpwp
	spi_write(`syncgen_reg2,16'h003C);//npwp
     

        spi_write(`syncgen_reg2,xxxxx);//Reg 1 : ADC Powerup
	spi_write(`syncgen_reg2,xxxx);

        spi_write(`syncgen_reg2,xxxx);//Reg 2 : DAC enable bit <1>
	spi_write(`syncgen_reg2,xxxx);
   
	spi_write(`syncgen_reg2,16'h000B);//fresh start to fft
	spi_write(`syncgen_reg2,16'h113);

        spi_write(`syncgen_reg2,16'h0003);//controller_en, mipi_digi_en
	spi_write(`syncgen_reg2,16'h113);

        spi_write(`syncgen_reg2,p_sequencer.spi_cfg.fft_size_ocal);  //fft_size = 1024
	spi_write(`syncgen_reg2,11'h107);

        spi_write(`syncgen_reg2,{1'b0,p_sequencer.spi_cfg.ocal_compress_scaling,p_sequencer.spi_cfg.sync_delay});
        spi_write(`syncgen_reg2,11'h108);

        spi_write(`syncgen_reg2,{11'd0,p_sequencer.spi_cfg.csi2_vc_mode,p_sequencer.spi_cfg.compress_8bit_mode,p_sequencer.spi_cfg.ocal_data_tx_mode}); //data_tx_mode should be 1,
	spi_write(`syncgen_reg2,11'h109);

   spi_write(`syncgen_reg2,{4'd0,p_sequencer.spi_cfg.fft0_bin_start_index_ocal});  //all stsrt index should be 0
   spi_write(`syncgen_reg2,11'h10A);

   spi_write(`syncgen_reg2,{4'd0,p_sequencer.spi_cfg.fft1_bin_start_index_ocal});  //all stsrt index should be 0
   spi_write(`syncgen_reg2,11'h10B);

   spi_write(`syncgen_reg2,{4'd0,p_sequencer.spi_cfg.fft2_bin_start_index_ocal});  //all stsrt index should be 0
   spi_write(`syncgen_reg2,11'h10C);

   spi_write(`syncgen_reg2,{4'd0,p_sequencer.spi_cfg.fft3_bin_start_index_ocal});  //all stsrt index should be 0
   spi_write(`syncgen_reg2,11'h10D);

   spi_write(`syncgen_reg2,{4'd0,p_sequencer.spi_cfg.fft_bin_capt_size_ocal-1});  //511
   spi_write(`syncgen_reg2,11'h10E);
   
   spi_write(`syncgen_reg2,p_sequencer.spi_cfg.no_of_chirps_ocal);  //1
   spi_write(`syncgen_reg2,11'h111);

   spi_write(`syncgen_reg2,{1'd0,p_sequencer.spi_cfg.header_en,1'b0,p_sequencer.spi_cfg.ocal_fft_data_size,p_sequencer.spi_cfg.half_precision_mode,
				p_sequencer.spi_cfg.mipi_virtual_channel,3'd0,p_sequencer.spi_cfg.device_id,p_sequencer.spi_cfg.mipi_tx_flush,1'b0}); //fft_data_size 0
   spi_write(`syncgen_reg2,11'h112);

        if(podm==1)begin
		spi_write(`syncgen_reg2,16'h4001);//data podm_mode
		spi_write(`syncgen_reg2,`PODM_MODE);//addr

		spi_write(`syncgen_reg2,16'h4001);//data sm_enable for OCAL 
		spi_write(`syncgen_reg2,`SM_ENABLE);//addr
	end
	else begin
		spi_write(`syncgen_reg2,16'h4000);//data podm_mode
		spi_write(`syncgen_reg2,`PODM_MODE);//addr

		spi_write(`syncgen_reg2,16'h0001);//data sm_enable for OCAL 
		spi_write(`syncgen_reg2,`SM_ENABLE);//addr
	end

	spi_write(`syncgen_reg2,p_sequencer.spi_cfg.adc0_dc_sub_real_reg_ocal);
	spi_write(`syncgen_reg2,11'h134); //addr of adc0 real reg

	spi_write(`syncgen_reg2,p_sequencer.spi_cfg.adc1_dc_sub_real_reg_ocal);
	spi_write(`syncgen_reg2,11'h135); //addr of adc1 real reg

	spi_write(`syncgen_reg2,p_sequencer.spi_cfg.adc2_dc_sub_real_reg_ocal);
	spi_write(`syncgen_reg2,11'h136); //addr of adc2 real reg
	
	spi_write(`syncgen_reg2,p_sequencer.spi_cfg.adc3_dc_sub_real_reg_ocal);
	spi_write(`syncgen_reg2,11'h137); //addr of adc3 real reg

	spi_write(`syncgen_reg2,p_sequencer.spi_cfg.adc0_dc_sub_imag_reg_ocal);
	spi_write(`syncgen_reg2,11'h138); //addr of imag adc0 reg

	spi_write(`syncgen_reg2,p_sequencer.spi_cfg.adc1_dc_sub_imag_reg_ocal);
	spi_write(`syncgen_reg2,11'h139); //addr of imag adc1 reg

	spi_write(`syncgen_reg2,p_sequencer.spi_cfg.adc2_dc_sub_imag_reg_ocal);
	spi_write(`syncgen_reg2,11'h13a); //addr of imag adc2 reg
	
	spi_write(`syncgen_reg2,p_sequencer.spi_cfg.adc3_dc_sub_imag_reg_ocal);
	spi_write(`syncgen_reg2,11'h13b); //addr of imag adc3 reg

	spi_write(`syncgen_reg2,{2'd0,p_sequencer.spi_cfg.filter_test_mode,p_sequencer.spi_cfg.f0_scale_factor,1'b0,    p_sequencer.spi_cfg.f4c_coeff_set,p_sequencer.spi_cfg.flip_adc_samples,     p_sequencer.spi_cfg.filter_bypass,p_sequencer.spi_cfg.iq_corr_bypass_ocal,p_sequencer.spi_cfg.pattern_en});
	spi_write(`syncgen_reg2,11'h12d); //addr of iq_corr_bypass_ocal

	spi_write(`syncgen_reg2,p_sequencer.spi_cfg.adc0_iq_corr_reg1_ocal);
	spi_write(`syncgen_reg2,11'h121); //addr

	spi_write(`syncgen_reg2,p_sequencer.spi_cfg.adc1_iq_corr_reg1_ocal);
	spi_write(`syncgen_reg2,11'h122); //addr

	spi_write(`syncgen_reg2,p_sequencer.spi_cfg.adc2_iq_corr_reg1_ocal);
	spi_write(`syncgen_reg2,11'h123); //addr
	
	spi_write(`syncgen_reg2,p_sequencer.spi_cfg.adc3_iq_corr_reg1_ocal);
	spi_write(`syncgen_reg2,11'h124); //addr

	spi_write(`syncgen_reg2,p_sequencer.spi_cfg.adc0_iq_corr_reg2_ocal);
	spi_write(`syncgen_reg2,11'h125); //addr

	spi_write(`syncgen_reg2,p_sequencer.spi_cfg.adc1_iq_corr_reg2_ocal);
	spi_write(`syncgen_reg2,11'h126); //addr

	spi_write(`syncgen_reg2,p_sequencer.spi_cfg.adc2_iq_corr_reg2_ocal);
	spi_write(`syncgen_reg2,11'h127); //addr
	
	spi_write(`syncgen_reg2,p_sequencer.spi_cfg.adc3_iq_corr_reg2_ocal);
	spi_write(`syncgen_reg2,11'h128); //addr
		
	spi_write(`syncgen_reg2,p_sequencer.spi_cfg.adc0_iq_corr_reg3_ocal);
	spi_write(`syncgen_reg2,11'h129); //addr

	spi_write(`syncgen_reg2,p_sequencer.spi_cfg.adc1_iq_corr_reg3_ocal);
	spi_write(`syncgen_reg2,11'h12a); //addr

	spi_write(`syncgen_reg2,p_sequencer.spi_cfg.adc2_iq_corr_reg3_ocal);
	spi_write(`syncgen_reg2,11'h12b); //addr
	
	spi_write(`syncgen_reg2,p_sequencer.spi_cfg.adc3_iq_corr_reg3_ocal);
	spi_write(`syncgen_reg2,11'h12c); //addr

        spi_write(`syncgen_reg2,16'h0006);
	spi_write(`syncgen_reg2,`OCAL_SIG_START_BIN); //addr

	spi_write(`syncgen_reg2,16'h000A);
	spi_write(`syncgen_reg2,`OCAL_SIG_END_BIN); //addr

        spi_write(`syncgen_reg2,16'h000B); //ocal_noise_start_bin
	spi_write(`syncgen_reg2,`OCAL_NOISE_START_BIN); //addr

	spi_write(`syncgen_reg2,16'h01FF); //ocal_noise_end_bin
	spi_write(`syncgen_reg2,`OCAL_NOISE_END_BIN); //addr

	spi_write(`syncgen_reg2,p_sequencer.spi_cfg.ocal_slice_select_0_reg); //ocal_slice_sel0
	spi_write(`syncgen_reg2,11'h1C8); //addr

        spi_write(`syncgen_reg2,p_sequencer.spi_cfg.ocal_slice_select_1_reg); //ocal_slice_sel1
	spi_write(`syncgen_reg2,11'h1C9); //addr

        spi_write(`syncgen_reg2,16'h0000); //ocal_avgd_chirp
	spi_write(`syncgen_reg2,11'h1DE); //addr
	
	spi_write(`syncgen_reg2,16'h003A);
	spi_write(`syncgen_reg2,`OCAL_EXP_SNR_MAX_CH0); //addr
	
	spi_write(`syncgen_reg2,16'h003A);
	spi_write(`syncgen_reg2,`OCAL_EXP_SNR_MAX_CH1); //addr

	spi_write(`syncgen_reg2,16'h003A);
	spi_write(`syncgen_reg2,`OCAL_EXP_SNR_MAX_CH2); //addr

	spi_write(`syncgen_reg2,16'h003A);
	spi_write(`syncgen_reg2,`OCAL_EXP_SNR_MAX_CH3); //addr
	
	spi_write(`syncgen_reg2,16'h0033);
	spi_write(`syncgen_reg2,`OCAL_EXP_SNR_MIN_CH0); //addr

	spi_write(`syncgen_reg2,16'h0033);
	spi_write(`syncgen_reg2,`OCAL_EXP_SNR_MIN_CH1); //addr

	spi_write(`syncgen_reg2,16'h0033);
	spi_write(`syncgen_reg2,`OCAL_EXP_SNR_MIN_CH2); //addr

	spi_write(`syncgen_reg2,16'h0033);
	spi_write(`syncgen_reg2,`OCAL_EXP_SNR_MIN_CH3); //addr

        spi_write(`syncgen_reg2,16'h04D8);
	spi_write(`syncgen_reg2,`OCAL_EXP_SIG_POW_MAX_CH0); //addr
	
	spi_write(`syncgen_reg2,16'h04D8);
	spi_write(`syncgen_reg2,`OCAL_EXP_SIG_POW_MAX_CH1); //addr

	spi_write(`syncgen_reg2,16'h04D8);
	spi_write(`syncgen_reg2,`OCAL_EXP_SIG_POW_MAX_CH2); //addr

	spi_write(`syncgen_reg2,16'h04D8);
	spi_write(`syncgen_reg2,`OCAL_EXP_SIG_POW_MAX_CH3); //addr
	
	spi_write(`syncgen_reg2,16'h04C4);
	spi_write(`syncgen_reg2,`OCAL_EXP_SIG_POW_MIN_CH0); //addr

	spi_write(`syncgen_reg2,16'h04C4);
	spi_write(`syncgen_reg2,`OCAL_EXP_SIG_POW_MIN_CH1); //addr

	spi_write(`syncgen_reg2,16'h04C4);
	spi_write(`syncgen_reg2,`OCAL_EXP_SIG_POW_MIN_CH2); //addr

	spi_write(`syncgen_reg2,16'h04C4);
	spi_write(`syncgen_reg2,`OCAL_EXP_SIG_POW_MIN_CH3); 

	
// power up write done

	//for(int i=0;i<p_sequencer.spi_cfg.no_of_chirps;i++)begin
	for(int i=0;i<2;i++)begin
		if(i==0)begin
		spi_write(`syncgen_reg2,p_sequencer.spi_cfg.fft_size * int'(4/p_sequencer.spi_cfg.dfe_mode));//tsync
		//spi_write(`syncgen_reg2,16'h2710);//tsync   using for fft
		//spi_write(`syncgen_reg2,16'h0FA0);//tsync   
		//spi_write(`syncgen_reg2,16'h7363);//tsync   using for filter
       		spi_write(`syncgen_reg2,16'd290);//tidle

		spi_write(11'h162,16'h0050);//dummy register
		spi_write(11'h162,11'h1F3);
		end

		if(i>0)begin
		spi_write(`syncgen_reg2,16'hFFFF);//tsync
       		spi_write(`syncgen_reg2,16'd290);//tidle
		spi_write(11'h162,16'h0007);//dummy register
		spi_write(11'h162,11'h113);
		end
	end

// power down write
	spi_write(`syncgen_reg2,16'h0040);//tpowerdown
	spi_write(`syncgen_reg2,16'h0009);//npowerdown
	
	//spi_write(11'h162,16'h0050);//dummy register
	//spi_write(11'h162,11'h2F4);
	
	//spi_write(`syncgen_reg2,16'h0000);//data podm_mode
	//spi_write(`syncgen_reg2,`PODM_MODE);//addr	

   spi_write(`syncgen_reg2,p_sequencer.spi_cfg.fft_size);  //fft_size = 1024
   spi_write(`syncgen_reg2,11'h107);

   spi_write(`syncgen_reg2,{11'd0,p_sequencer.spi_cfg.csi2_vc_mode,p_sequencer.spi_cfg.compress_8bit_mode,p_sequencer.spi_cfg.data_tx_mode}); //data_tx_mode should be 1,
   spi_write(`syncgen_reg2,11'h109);

   spi_write(`syncgen_reg2,{4'd0,p_sequencer.spi_cfg.fft0_bin_start_index});  //all stsrt index should be 0
   spi_write(`syncgen_reg2,11'h10A);

   spi_write(`syncgen_reg2,{4'd0,p_sequencer.spi_cfg.fft1_bin_start_index});  //all stsrt index should be 0
   spi_write(`syncgen_reg2,11'h10B);

   spi_write(`syncgen_reg2,{4'd0,p_sequencer.spi_cfg.fft2_bin_start_index});  //all stsrt index should be 0
   spi_write(`syncgen_reg2,11'h10C);

   spi_write(`syncgen_reg2,{4'd0,p_sequencer.spi_cfg.fft3_bin_start_index});  //all stsrt index should be 0
   spi_write(`syncgen_reg2,11'h10D);

   spi_write(`syncgen_reg2,{4'd0,p_sequencer.spi_cfg.fft_bin_capt_size-1});  //511
   spi_write(`syncgen_reg2,11'h10E);
   
   spi_write(`syncgen_reg2,p_sequencer.spi_cfg.no_of_chirps);  //1
   spi_write(`syncgen_reg2,11'h111);

   spi_write(`syncgen_reg2,16'h0000);//data sm_enable for OCAL 
   spi_write(`syncgen_reg2,`SM_ENABLE);//addr

// power down write done 
  
endtask // sync_gen_ocal_snr_rxgain
