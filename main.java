public class main {
    public static void main(String [] args){

        car myCar=new car();
        car myCar2=new car();
        
        print(myCar);
        
        
        car.start();
        myCar.brake();

    }
    static void print(car info){
       System.out.println("brand: "+info.brand);
       System.out.println("model: "+info.model);
       System.out.println("price: "+info.price);
       System.out.println("Automatic"+info.automatic);
       System.out.println("Gas Powered: "+info.isGas);
       System.out.println("Color: "+info.Color);
       System.out.println("Year: "+info.year);

    }
}


